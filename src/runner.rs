use crate::errors::HemError;
use crate::{CalculationResult, RunInput};
use std::collections::HashMap;
use std::future::Future;
use std::hash::Hash;

/// Public trait defining how multiple HEM calculations can be run together, whether serially, in parallel on the same machine, or fanned out to different computing nodes.
pub trait RunsBatchedHem {
    type Key: Hash + Eq + Ord;

    fn run_batched_hem(
        &self,
        inputs: &HashMap<Self::Key, RunInput>,
    ) -> impl Future<Output = Result<HashMap<Self::Key, CalculationResult>, BatchError<Self::Key>>>;
}

pub trait RunsBatchedHemAsync: Send {
    type Key: Hash + Eq + Send + Sync + Ord;

    fn run_batched_hem(
        &self,
        inputs: &HashMap<Self::Key, RunInput>,
    ) -> impl Future<Output = Result<HashMap<Self::Key, CalculationResult>, BatchError<Self::Key>>>;
}

pub enum BatchError<K: Hash + Eq + Ord> {
    BatchFailed(anyhow::Error),
    CalculationFailures(Vec<BatchFailure<K>>),
}

pub struct BatchFailure<K: Hash + Eq + Ord> {
    pub key: K,
    pub error: HemError,
}

impl<K> From<Vec<BatchFailure<K>>> for BatchError<K>
where
    K: Hash + Eq + Ord,
{
    fn from(failures: Vec<BatchFailure<K>>) -> Self {
        BatchError::CalculationFailures(failures)
    }
}

#[cfg(feature = "use-aws-step-functions")]
pub mod aws_step_functions {
    use crate::output::Output;
    use crate::runner::{BatchError, RunsBatchedHemAsync};
    use crate::{CalculationResult, RunInput};
    use anyhow::anyhow;
    use aws_sdk_sfn::Client;
    use serde::de::Error;
    use serde_json::value::RawValue;
    use std::collections::HashMap;
    use std::hash::Hash;
    use std::marker::PhantomData;
    use std::sync::Arc;
    use tracing::info;

    pub struct AwsStepFunctionHemRunner<'a, T> {
        state_machine_arn: String,
        client: &'a Client,
        _key: PhantomData<T>,
    }

    impl<'a, T> AwsStepFunctionHemRunner<'a, T> {
        pub fn new(state_machine_arn: String, client: &'a Client) -> Self {
            Self {
                state_machine_arn,
                client,
                _key: PhantomData,
            }
        }
    }

    impl<'a, T: Hash + Eq + Ord + Send + Sync + Clone> RunsBatchedHemAsync
        for AwsStepFunctionHemRunner<'a, T>
    {
        type Key = T;

        async fn run_batched_hem(
            &self,
            inputs: &HashMap<Self::Key, RunInput<'_>>,
        ) -> Result<HashMap<Self::Key, CalculationResult>, BatchError<Self::Key>> {
            info!("in run_batched_hem in AwsStepFunctionHemRunner!");
            let (keys, payloads): (Vec<Self::Key>, Vec<_>) = inputs
                .iter()
                .map(|(key, payload)| (key.clone(), payload))
                .unzip();
            let payloads: Vec<Box<RawValue>> = payloads
                .into_iter()
                .map(|payload| {
                    let json = payload
                        .as_json_string()
                        .map_err(|_| serde_json::Error::custom("Failed to parse JSON"))?;
                    serde_json::from_str::<Box<RawValue>>(&json)
                })
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| {
                    BatchError::BatchFailed(anyhow!(
                        "Error happened while parsing payloads for step function: {e:?}"
                    ))
                })?;

            let out = self
                .client
                .start_sync_execution()
                .state_machine_arn(self.state_machine_arn.clone())
                .input(serde_json::to_string(&payloads).map_err(|e| {
                    BatchError::BatchFailed(anyhow!(
                        "Error happened while serializing payloads for step function: {e:?}"
                    ))
                })?)
                .send()
                .await
                .map_err(|e| {
                    BatchError::BatchFailed(anyhow!(
                        "Error happened while invoking step function: {e:?}"
                    ))
                })?;

            if let Some(output) = out.output() {
                let outputs: Vec<Output> = serde_json::from_str(output)
                    .map_err(|e| BatchError::BatchFailed(anyhow!(e)))?;
                let calculation_results: HashMap<Self::Key, CalculationResult> = outputs
                    .into_iter()
                    .enumerate()
                    .map(|(i, output)| {
                        Ok::<(Self::Key, CalculationResult), BatchError<Self::Key>>((
                            keys[i].clone(),
                            CalculationResult::new(
                                Arc::new(
                                    serde_json::from_str(payloads[i].get())
                                        .map_err(|e| BatchError::BatchFailed(anyhow!("Error happened while deserialising HEM calculation results from step function: {e:?}")))?,
                                ),
                                output,
                            ),
                        ))
                    })
                    .collect::<Result<_, _>>()?;
                Ok(calculation_results)
            } else {
                Err(BatchError::BatchFailed(anyhow!(
                    "No response received from step function!"
                )))
            }
        }
    }
}

#[cfg(feature = "rayon")]
pub mod rayon {
    use crate::errors::HemError;
    use crate::input::Input;
    use crate::output_writer::OutputWriter;
    use crate::runner::{BatchError, BatchFailure, RunsBatchedHemAsync};
    use crate::{run_project, CalculationResult, RunInput};
    use anyhow::anyhow;
    use rayon::prelude::*;
    use std::collections::HashMap;
    use std::hash::Hash;
    use std::marker::PhantomData;

    pub struct RayonRunner<T, U: OutputWriter> {
        output_writer: U,
        heat_balance: bool,
        detailed_output_heating_cooling: bool,
        _key: PhantomData<T>,
    }

    impl<T, U> RayonRunner<T, U>
    where
        U: OutputWriter,
    {
        pub fn new(
            output_writer: U,
            heat_balance: Option<bool>,
            detailed_output_heating_cooling: Option<bool>,
        ) -> Self {
            let heat_balance = heat_balance.unwrap_or(false);
            let detailed_output_heating_cooling = detailed_output_heating_cooling.unwrap_or(false);

            Self {
                output_writer,
                heat_balance,
                detailed_output_heating_cooling,
                _key: PhantomData,
            }
        }
    }

    impl<T: Hash + Eq + Ord + Send + Sync + Clone, U: OutputWriter> RunsBatchedHemAsync
        for RayonRunner<T, U>
    {
        type Key = T;

        async fn run_batched_hem(
            &self,
            inputs: &HashMap<Self::Key, RunInput<'_>>,
        ) -> Result<HashMap<Self::Key, CalculationResult>, BatchError<Self::Key>> {
            let results: HashMap<Self::Key, Result<CalculationResult, HemError>> = inputs
                .par_iter()
                .map(|(key, input)| {
                    let input: Result<Input, HemError> = match input {
                        RunInput::Json(json) => serde_json::from_value(json.clone())
                            .map_err(|err| HemError::InvalidRequest(anyhow!(err))),
                        RunInput::Read(read) => {
                            let mut reader = read.write();
                            serde_json::from_reader(&mut *reader)
                                .map_err(|err| HemError::InvalidRequest(anyhow!(err)))
                        }
                    };

                    (
                        key.clone(),
                        input.and_then(|input| {
                            run_project(
                                input,
                                None,
                                None,
                                self.heat_balance,
                                self.detailed_output_heating_cooling,
                            )
                        }),
                    )
                })
                .collect();

            let mut calculation_results = HashMap::default();
            let mut errors: Vec<BatchFailure<Self::Key>> = Vec::new();

            for (key, result) in results {
                match result {
                    Ok(calculation_result) => {
                        calculation_results.insert(key, calculation_result);
                    }
                    Err(err) => {
                        errors.push(BatchFailure { key, error: err });
                    }
                }
            }

            if errors.is_empty() {
                Ok(calculation_results)
            } else {
                Err(errors.into())
            }
        }
    }
}
