// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

use std::fmt;

use crate::ffi;
use crate::ffi::uno_int;

/// Type of the optimization problem.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ProblemType {
    /// Linear problem (`UNO_PROBLEM_LINEAR`).
    Linear,
    /// Quadratic problem (`UNO_PROBLEM_QUADRATIC`).
    Quadratic,
    /// Nonlinear problem (`UNO_PROBLEM_NONLINEAR`).
    Nonlinear,
}

impl ProblemType {
    pub(crate) fn to_c(self) -> uno_int {
        match self {
            Self::Linear => ffi::UNO_PROBLEM_LINEAR,
            Self::Quadratic => ffi::UNO_PROBLEM_QUADRATIC,
            Self::Nonlinear => ffi::UNO_PROBLEM_NONLINEAR,
        }
    }
}

/// Optimization sense of the objective.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Sense {
    /// Minimize the objective (`UNO_MINIMIZE`).
    Minimize,
    /// Maximize the objective (`UNO_MAXIMIZE`).
    Maximize,
}

impl Sense {
    pub(crate) fn to_c(self) -> uno_int {
        match self {
            Self::Minimize => ffi::UNO_MINIMIZE,
            Self::Maximize => ffi::UNO_MAXIMIZE,
        }
    }
}

/// Triangular part of the (symmetric) Lagrangian Hessian provided by the user.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Triangle {
    /// Lower triangle: row index ≥ column index (`UNO_LOWER_TRIANGLE`).
    Lower,
    /// Upper triangle: row index ≤ column index (`UNO_UPPER_TRIANGLE`).
    Upper,
}

impl Triangle {
    pub(crate) fn to_c(self) -> uno_int {
        match self {
            Self::Lower => ffi::UNO_LOWER_TRIANGLE,
            Self::Upper => ffi::UNO_UPPER_TRIANGLE,
        }
    }
}

/// Sign convention of the Lagrangian, which determines the sign of the constraint multipliers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum LagrangianSignConvention {
    /// L(x, y) = ρ f(x) − yᵀ c(x) (`UNO_MULTIPLIER_NEGATIVE`). This is the default.
    #[default]
    Negative,
    /// L(x, y) = ρ f(x) + yᵀ c(x) (`UNO_MULTIPLIER_POSITIVE`).
    Positive,
}

impl LagrangianSignConvention {
    pub(crate) fn to_c(self) -> uno_int {
        match self {
            Self::Negative => ffi::UNO_MULTIPLIER_NEGATIVE,
            Self::Positive => ffi::UNO_MULTIPLIER_POSITIVE,
        }
    }
}

/// Type of a solver option.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum OptionType {
    /// Integer option.
    Integer,
    /// Floating-point option.
    Double,
    /// Boolean option.
    Bool,
    /// String option.
    String,
}

impl OptionType {
    pub(crate) fn from_c(option_type: uno_int) -> Option<Self> {
        match option_type {
            ffi::UNO_OPTION_TYPE_INTEGER => Some(Self::Integer),
            ffi::UNO_OPTION_TYPE_DOUBLE => Some(Self::Double),
            ffi::UNO_OPTION_TYPE_BOOL => Some(Self::Bool),
            ffi::UNO_OPTION_TYPE_STRING => Some(Self::String),
            _ => None,
        }
    }
}

/// Outcome of an optimization that was carried out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum OptimizationStatus {
    /// The optimization terminated successfully (`UNO_OPTIMIZATION_SUCCESS`); see [`SolutionStatus`] for the type of
    /// point.
    Success,
    /// The iteration limit was reached (`UNO_OPTIMIZATION_ITERATION_LIMIT`).
    IterationLimit,
    /// The time limit was reached (`UNO_OPTIMIZATION_TIME_LIMIT`).
    TimeLimit,
    /// An evaluation failed and could not be recovered from (`UNO_OPTIMIZATION_EVALUATION_ERROR`).
    EvaluationError,
    /// An algorithmic error occurred (`UNO_OPTIMIZATION_ALGORITHMIC_ERROR`).
    AlgorithmicError,
    /// A callback requested the termination (`UNO_OPTIMIZATION_USER_TERMINATION`).
    UserTermination,
    /// The optimization was interrupted, e.g. by SIGINT (`UNO_OPTIMIZATION_USER_INTERRUPTION`).
    UserInterruption,
    /// No progress could be made before a solution could be certified (`UNO_OPTIMIZATION_STAGNATION`); the solution
    /// status ([`SolutionStatus::FeasibleSmallStep`] or [`SolutionStatus::InfeasibleSmallStep`]) tells whether the
    /// final iterate is feasible.
    Stagnation,
    /// A status code unknown to this version of the crate.
    Unknown(uno_int),
}

impl OptimizationStatus {
    pub(crate) fn from_c(status: uno_int) -> Self {
        match status {
            ffi::UNO_OPTIMIZATION_SUCCESS => Self::Success,
            ffi::UNO_OPTIMIZATION_ITERATION_LIMIT => Self::IterationLimit,
            ffi::UNO_OPTIMIZATION_TIME_LIMIT => Self::TimeLimit,
            ffi::UNO_OPTIMIZATION_EVALUATION_ERROR => Self::EvaluationError,
            ffi::UNO_OPTIMIZATION_ALGORITHMIC_ERROR => Self::AlgorithmicError,
            ffi::UNO_OPTIMIZATION_USER_TERMINATION => Self::UserTermination,
            ffi::UNO_OPTIMIZATION_USER_INTERRUPTION => Self::UserInterruption,
            ffi::UNO_OPTIMIZATION_STAGNATION => Self::Stagnation,
            other => Self::Unknown(other),
        }
    }
}

impl fmt::Display for OptimizationStatus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Success => f.write_str("success"),
            Self::IterationLimit => f.write_str("iteration limit"),
            Self::TimeLimit => f.write_str("time limit"),
            Self::EvaluationError => f.write_str("evaluation error"),
            Self::AlgorithmicError => f.write_str("algorithmic error"),
            Self::UserTermination => f.write_str("user termination"),
            Self::UserInterruption => f.write_str("user interruption"),
            Self::Stagnation => f.write_str("stagnation"),
            Self::Unknown(status) => write!(f, "unknown optimization status {status}"),
        }
    }
}

/// Type of the point returned by the optimization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SolutionStatus {
    /// The point is not optimal (`UNO_SOLUTION_NOT_OPTIMAL`).
    NotOptimal,
    /// Feasible stationary point (`UNO_SOLUTION_FEASIBLE_KKT_POINT`).
    FeasibleKktPoint,
    /// Stationary point without constraint qualification (`UNO_SOLUTION_FEASIBLE_FJ_POINT`).
    FeasibleFjPoint,
    /// Infeasible stationary point of the constraint violation (`UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT`).
    InfeasibleStationaryPoint,
    /// Feasible point, small step (`UNO_SOLUTION_FEASIBLE_SMALL_STEP`).
    FeasibleSmallStep,
    /// Infeasible point, small step (`UNO_SOLUTION_INFEASIBLE_SMALL_STEP`).
    InfeasibleSmallStep,
    /// The iterates diverge (`UNO_SOLUTION_DIVERGING_ITERATE`).
    DivergingIterate,
    /// The objective is unbounded (`UNO_SOLUTION_UNBOUNDED_OBJECTIVE`).
    UnboundedObjective,
    /// A status code unknown to this version of the crate.
    Unknown(uno_int),
}

impl SolutionStatus {
    pub(crate) fn from_c(status: uno_int) -> Self {
        match status {
            ffi::UNO_SOLUTION_NOT_OPTIMAL => Self::NotOptimal,
            ffi::UNO_SOLUTION_FEASIBLE_KKT_POINT => Self::FeasibleKktPoint,
            ffi::UNO_SOLUTION_FEASIBLE_FJ_POINT => Self::FeasibleFjPoint,
            ffi::UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT => Self::InfeasibleStationaryPoint,
            ffi::UNO_SOLUTION_FEASIBLE_SMALL_STEP => Self::FeasibleSmallStep,
            ffi::UNO_SOLUTION_INFEASIBLE_SMALL_STEP => Self::InfeasibleSmallStep,
            ffi::UNO_SOLUTION_DIVERGING_ITERATE => Self::DivergingIterate,
            ffi::UNO_SOLUTION_UNBOUNDED_OBJECTIVE => Self::UnboundedObjective,
            other => Self::Unknown(other),
        }
    }
}

impl fmt::Display for SolutionStatus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotOptimal => f.write_str("not optimal"),
            Self::FeasibleKktPoint => f.write_str("feasible KKT point"),
            Self::FeasibleFjPoint => f.write_str("feasible Fritz-John point"),
            Self::InfeasibleStationaryPoint => f.write_str("infeasible stationary point"),
            Self::FeasibleSmallStep => f.write_str("feasible small step"),
            Self::InfeasibleSmallStep => f.write_str("infeasible small step"),
            Self::DivergingIterate => f.write_str("diverging iterate"),
            Self::UnboundedObjective => f.write_str("unbounded objective"),
            Self::Unknown(status) => write!(f, "unknown solution status {status}"),
        }
    }
}

/// Error that a callback can return instead of a value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EvaluationError {
    /// The function cannot be evaluated at this point: Uno may try another point (e.g. by shortening the step).
    Failed,
    /// Stop the optimization: it terminates with [`OptimizationStatus::UserTermination`].
    Terminate,
}

impl EvaluationError {
    // the return code of a C callback
    pub(crate) fn to_c(self) -> uno_int {
        match self {
            Self::Failed => 1,
            Self::Terminate => -1,
        }
    }
}

impl fmt::Display for EvaluationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Failed => "evaluation failed",
            Self::Terminate => "termination requested",
        })
    }
}

impl std::error::Error for EvaluationError {}

mod sealed {
    pub trait Sealed {}
    impl Sealed for f64 {}
    impl Sealed for () {}
    impl<T> Sealed for Result<T, super::EvaluationError> {}
}

/// Return type of an objective closure: either `f64`, or `Result<f64, EvaluationError>` for a closure that may fail.
pub trait IntoObjectiveValue: sealed::Sealed {
    #[doc(hidden)]
    fn into_objective_value(self) -> Result<f64, EvaluationError>;
}

impl IntoObjectiveValue for f64 {
    fn into_objective_value(self) -> Result<f64, EvaluationError> {
        Ok(self)
    }
}

impl IntoObjectiveValue for Result<f64, EvaluationError> {
    fn into_objective_value(self) -> Result<f64, EvaluationError> {
        self
    }
}

/// Return type of a closure that fills an output slice: either `()`, or `Result<(), EvaluationError>` for a
/// closure that may fail.
pub trait IntoEvaluationResult: sealed::Sealed {
    #[doc(hidden)]
    fn into_evaluation_result(self) -> Result<(), EvaluationError>;
}

impl IntoEvaluationResult for () {
    fn into_evaluation_result(self) -> Result<(), EvaluationError> {
        Ok(())
    }
}

impl IntoEvaluationResult for Result<(), EvaluationError> {
    fn into_evaluation_result(self) -> Result<(), EvaluationError> {
        self
    }
}
