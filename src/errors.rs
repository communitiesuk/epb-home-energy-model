use crate::corpus::RunError;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum HemError {
    #[non_exhaustive]
    #[error("Request was considered invalid due to error: {0}")]
    InvalidRequest(#[source] Box<dyn std::error::Error + Send + Sync + 'static>),
    #[error("Uncaught error during wrapper preprocessing: {0}")]
    PanicInWrapper(String),
    #[error("Error identified during HEM calculation: {0}")]
    FailureInCalculation(#[from] RunError),
    #[error("Uncaught error during HEM calculation: {0}")]
    PanicInCalculation(String),
    #[error("Error during wrapper postprocessing: {0}")]
    ErrorInPostprocessing(PostprocessingError),
    #[error("Error during writing output files: {0}")]
    ErrorWritingOutputFiles(#[source] anyhow::Error),
    #[error("There was insufficient contextual data available for the requested calculation: {0}")]
    InsufficientContextualData(#[source] anyhow::Error),
    #[error("Error from bad standing files: {0}")]
    ErrorFromBadStandingFiles(#[source] anyhow::Error),
    #[error("General uncaught error: {0}")]
    GeneralPanic(String),
    #[error("An error occurred in the infrastructure in which HEM was running: {0}")]
    Infrastructure(String),
    #[error("{0}")]
    NotImplemented(NotImplementedError),
}

#[derive(Debug, Error)]
#[error(transparent)]
pub struct PostprocessingError {
    error: anyhow::Error,
}

impl PostprocessingError {
    pub fn new(error: anyhow::Error) -> Self {
        Self { error }
    }
}

/// An error representing that an area of functionality has not been implemented.
#[derive(Clone, Debug, Error)]
#[error("Not implemented: {0}")]
pub struct NotImplementedError(String);

impl NotImplementedError {
    pub(crate) fn new(message: &str) -> Self {
        NotImplementedError(message.to_string())
    }
}
