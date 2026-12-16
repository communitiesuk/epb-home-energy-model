//! Warnings are emitted by the engine when it encounters a situation that is not an error, but that may be problematic.
//! This module deals with how to structure and emit warnings.

use std::fmt::{Debug, Display};
use tracing::warn;

pub trait Warning: Clone + Debug + Display {}

#[derive(Clone, Copy, Debug, Hash)]
#[must_use = "this `ResultWithWarning` may be an `Err` variant, which should be handled, or an `OkWithWarning` variant, which should processed appropriately"]
pub enum ResultWithWarning<T, E, W: Warning> {
    // equivalent to Result::Ok
    Ok(T),
    // equivalent to Result::Ok but with warnings - expected value was returned
    OkWithWarning((T, W)),
    // equivalent to Result::Err
    Err(E),
}

impl<T, E: Debug + Display, W: Warning> ResultWithWarning<T, E, W> {
    pub fn unwrap(self) -> T {
        match self {
            ResultWithWarning::Ok(value) => value,
            ResultWithWarning::OkWithWarning((value, _)) => {
                warn!("unwrap called on ResultWithWarning::OkWithWarning, so warning ignored");
                value
            }
            ResultWithWarning::Err(error) => {
                panic!("unwrap called on ResultWithWarning::Err: {:?}", error)
            }
        }
    }

    pub fn is_ok(&self) -> bool {
        matches!(
            self,
            ResultWithWarning::Ok(_) | ResultWithWarning::OkWithWarning(_)
        )
    }

    pub fn is_ok_with_no_warning(&self) -> bool {
        matches!(self, ResultWithWarning::Ok(_))
    }

    pub fn is_ok_with_warning(&self) -> bool {
        matches!(self, ResultWithWarning::OkWithWarning(_))
    }

    pub fn is_err(&self) -> bool {
        matches!(self, ResultWithWarning::Err(_))
    }

    pub fn unwrap_err(&self) -> &E {
        match self {
            ResultWithWarning::Err(error) => error,
            _ => panic!(
                "unwrap_err called on ResultWithWarning::Ok or ResultWithWarning::OkWithWarning"
            ),
        }
    }

    pub fn warning(&self) -> Option<&W> {
        match self {
            ResultWithWarning::OkWithWarning((_, warning)) => Some(warning),
            _ => None,
        }
    }
}

impl<T, E: Debug + Display, W: Warning> From<Result<T, E>> for ResultWithWarning<T, E, W> {
    fn from(result: Result<T, E>) -> Self {
        match result {
            Ok(value) => ResultWithWarning::Ok(value),
            Err(error) => ResultWithWarning::Err(error),
        }
    }
}

impl Warning for String {}
impl Warning for &'static str {}

pub(crate) fn maybe_warning<T, E, W: Warning>(
    value: T,
    warning: Option<W>,
) -> ResultWithWarning<T, E, W> {
    match warning {
        Some(warning) => ResultWithWarning::OkWithWarning((value, warning)),
        None => ResultWithWarning::Ok(value),
    }
}
