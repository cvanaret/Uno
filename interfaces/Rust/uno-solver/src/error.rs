// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

use std::fmt;

use crate::ffi;
use crate::ffi::uno_int;

/// Error returned by the functions of the safe API.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum UnoError {
    /// An argument was rejected by the Rust layer before reaching Uno (wrong length, index out of range, string
    /// with an interior NUL byte, ...).
    InvalidArgument(String),
    /// A function of the C API that builds the model failed (Uno prints the reason as a warning).
    Model {
        /// Name of the C function that failed.
        function: &'static str,
    },
    /// A function of the C API that deals with options failed.
    Option {
        /// The reason of the failure.
        kind: OptionErrorKind,
        /// The option, preset or file concerned.
        name: String,
    },
    /// `uno_optimize` could not carry out the optimization: no result is available.
    ///
    /// The outcome of an optimization that was carried out (including its failures: iteration limit, evaluation
    /// error, ...) is reported by [`crate::Solution::optimization_status`] instead.
    Optimize(OptimizeErrorKind),
    /// A result getter of the C API failed after a successful `uno_optimize` (should not happen).
    Result {
        /// Name of the C function that failed.
        function: &'static str,
        /// The status code returned by the C function.
        status: uno_int,
    },
    /// [`crate::Solver::solve`], [`crate::set_default_logger_stream`] or [`crate::reset_default_logger_stream`] was
    /// called from a callback during a solve, or from the default logger closure.
    SolveInProgress,
}

/// Reason why a function of the C API that deals with options failed (the `UNO_OPTIONS_*` status codes).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum OptionErrorKind {
    /// Null solver, option name, option value or file name (`UNO_OPTIONS_INVALID_ARGUMENT`).
    InvalidArgument,
    /// No option has this name (`UNO_OPTIONS_NOT_FOUND`).
    NotFound,
    /// The option exists, but has a different type (`UNO_OPTIONS_WRONG_TYPE`).
    WrongType,
    /// The value is not valid for this option (`UNO_OPTIONS_INVALID_VALUE`).
    InvalidValue,
    /// The option file cannot be opened or is malformed (`UNO_OPTIONS_INVALID_FILE`).
    InvalidFile,
    /// The option has no value: no default value, and set neither by the user nor by the preset
    /// (`UNO_OPTIONS_NOT_SET`).
    NotSet,
    /// Any other error (`UNO_OPTIONS_ERROR`, or an unknown status code).
    Other,
}

impl OptionErrorKind {
    pub(crate) fn from_status(status: uno_int) -> Self {
        match status {
            ffi::UNO_OPTIONS_INVALID_ARGUMENT => Self::InvalidArgument,
            ffi::UNO_OPTIONS_NOT_FOUND => Self::NotFound,
            ffi::UNO_OPTIONS_WRONG_TYPE => Self::WrongType,
            ffi::UNO_OPTIONS_INVALID_VALUE => Self::InvalidValue,
            ffi::UNO_OPTIONS_INVALID_FILE => Self::InvalidFile,
            ffi::UNO_OPTIONS_NOT_SET => Self::NotSet,
            _ => Self::Other,
        }
    }
}

/// Reason why `uno_optimize` could not carry out the optimization (the `UNO_OPTIMIZE_*` status codes).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum OptimizeErrorKind {
    /// Null solver or model (`UNO_OPTIMIZE_INVALID_ARGUMENT`).
    InvalidArgument,
    /// The model has neither an objective nor constraints (`UNO_OPTIMIZE_INVALID_MODEL`).
    InvalidModel,
    /// The options cannot be resolved, e.g. the "auto" preset without any subproblem solver available
    /// (`UNO_OPTIMIZE_INVALID_OPTIONS`).
    InvalidOptions,
    /// Any other error, e.g. out of memory (`UNO_OPTIMIZE_ERROR`, or an unknown status code).
    Other,
}

impl OptimizeErrorKind {
    pub(crate) fn from_status(status: uno_int) -> Self {
        match status {
            ffi::UNO_OPTIMIZE_INVALID_ARGUMENT => Self::InvalidArgument,
            ffi::UNO_OPTIMIZE_INVALID_MODEL => Self::InvalidModel,
            ffi::UNO_OPTIMIZE_INVALID_OPTIONS => Self::InvalidOptions,
            _ => Self::Other,
        }
    }
}

impl fmt::Display for OptionErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidArgument => "invalid argument",
            Self::NotFound => "no option has this name",
            Self::WrongType => "the option has a different type",
            Self::InvalidValue => "invalid value for this option",
            Self::InvalidFile => "the option file cannot be opened or is malformed",
            Self::NotSet => "the option has no value",
            Self::Other => "unknown error",
        })
    }
}

impl fmt::Display for OptimizeErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidArgument => "invalid solver or model",
            Self::InvalidModel => "the model has neither an objective nor constraints",
            Self::InvalidOptions => "the options cannot be resolved",
            Self::Other => "unknown error",
        })
    }
}

impl fmt::Display for UnoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidArgument(message) => write!(f, "invalid argument: {message}"),
            Self::Model { function } => write!(f, "`{function}` failed"),
            Self::Option { kind, name } => write!(f, "option `{name}`: {kind}"),
            Self::Optimize(kind) => write!(f, "the optimization could not be carried out: {kind}"),
            Self::Result { function, status } => write!(f, "`{function}` failed with status {status}"),
            Self::SolveInProgress => f.write_str("not allowed during a solve (from a callback)"),
        }
    }
}

impl std::error::Error for UnoError {}

/// Shorthand for `Result<T, UnoError>`.
pub type Result<T> = std::result::Result<T, UnoError>;

pub(crate) fn invalid_argument(message: impl Into<String>) -> UnoError {
    UnoError::InvalidArgument(message.into())
}

pub(crate) fn check_model(ok: bool, function: &'static str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(UnoError::Model { function })
    }
}

pub(crate) fn check_option(status: uno_int, name: &str) -> Result<()> {
    if status == ffi::UNO_OPTIONS_SUCCESS {
        Ok(())
    } else {
        Err(UnoError::Option { kind: OptionErrorKind::from_status(status), name: name.to_owned() })
    }
}

pub(crate) fn check_result(status: uno_int, function: &'static str) -> Result<()> {
    if status == ffi::UNO_RESULT_SUCCESS {
        Ok(())
    } else {
        Err(UnoError::Result { function, status })
    }
}
