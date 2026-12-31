// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

//! Rust interface to [Uno](https://github.com/cvanaret/Uno), a solver for nonlinearly constrained optimization
//!
//! ```text
//! min_x f(x)  s.t.  c_L ≤ c(x) ≤ c_U,  x_L ≤ x ≤ x_U
//! ```
//!
//! The crate has two layers:
//! - a safe API: describe a [`Problem`] with Rust closures, and solve it with a [`Solver`];
//! - the raw bindings to the C API in [`ffi`] (generated from `Uno_C_API.h`), for full control over the FFI boundary.
//!
//! # Example: HS015
//!
//! ```
//! use uno_solver::{Problem, ProblemType, Sense, Solver, Triangle};
//!
//! # fn main() -> Result<(), uno_solver::UnoError> {
//! let inf = f64::INFINITY;
//! let mut problem = Problem::new(ProblemType::Nonlinear, &[-inf, -inf], &[0.5, inf])?;
//! problem
//!     // f(x) = 100 (x₁ − x₀²)² + (1 − x₀)², and its gradient
//!     .set_objective(
//!         Sense::Minimize,
//!         |x, _context| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
//!         |x, gradient, _context| {
//!             gradient[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
//!             gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
//!         },
//!     )?
//!     // 1 ≤ x₀x₁ and 0 ≤ x₀ + x₁², and their Jacobian in COOrdinate format
//!     .set_constraints(
//!         |x, c, _context| {
//!             c[0] = x[0] * x[1];
//!             c[1] = x[0] + x[1] * x[1];
//!         },
//!         &[1.0, 0.0],
//!         &[inf, inf],
//!         &[0, 1, 0, 1],
//!         &[0, 0, 1, 1],
//!         |x, jacobian, _context| jacobian.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]),
//!     )?
//!     // lower triangle of the Lagrangian Hessian ρ∇²f(x) − Σ yⱼ∇²cⱼ(x)
//!     .set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, y, hessian, _context| {
//!         hessian[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
//!         hessian[1] = -400.0 * rho * x[0] - y[0];
//!         hessian[2] = 200.0 * rho - 2.0 * y[1];
//!     })?
//!     .set_initial_primal_iterate(&[-2.0, 1.0])?;
//!
//! let mut solver = Solver::new();
//! solver.set_preset("ipopt")?.set_option("hessian_model", "exact")?.set_option("logger", "SILENT")?;
//! let solution = solver.solve(&mut problem)?;
//! assert!(solution.is_optimal());
//! assert!((solution.primals[0] - 0.5).abs() < 1e-6 && (solution.primals[1] - 2.0).abs() < 1e-6);
//! # Ok(())
//! # }
//! ```
//!
//! # Closures
//!
//! The closures receive slices of the appropriate lengths, and either return their value directly (`f64` for the
//! objective, `()` for the closures that fill an output slice), or a `Result` whose error is an
//! [`EvaluationError`]: [`EvaluationError::Failed`] if the function cannot be evaluated at this point (Uno may then
//! try another point), [`EvaluationError::Terminate`] to stop the optimization. They may borrow data from their
//! environment. A panic in a closure stops the optimization and is propagated by [`Solver::solve`].
//!
//! Every closure receives as its last argument the [`EvaluationContext`] of the evaluated point, to which it can
//! attach a workspace that keeps the quantities computed at that point (e.g. shared by the objective and the
//! constraints). Closures that do not need it ignore it (`_context`), as in the example above.
//!
//! # Linking
//!
//! By default (feature `download`), the prebuilt Uno binaries of the GitHub release that matches the bindings are
//! downloaded at build time: nothing else needs to be installed. To use your own build of Uno, set `UNO_LIB_DIR` to the
//! directory that contains libuno, or install it where pkg-config finds it. See [`ffi`] for the details.
//!
//! # Thread safety
//!
//! Some subproblem solvers of Uno (BQPD, MUMPS) have global state, so the calls to the C API are serialized by a
//! global lock: concurrent solves from several threads run one after the other. Each solver has its own logger
//! stream ([`Solver::set_logger_stream`]), so the output of solvers used from different threads does not get mixed
//! up. The lock is reentrant on the solving thread, so the callbacks may use the API (except [`Solver::solve`]); a thread spawned by a callback must not use the API while the callback
//! waits for it, which would deadlock. [`Problem`] and [`Solver`] are neither `Send` nor `Sync` (their closures need
//! not be): create them on the thread that uses them.

#![warn(missing_docs)]

/// Raw bindings to the C API (the crate [`uno-solver-sys`](https://crates.io/crates/uno-solver-sys)), generated
/// from `Uno_C_API.h`.
pub use uno_solver_sys as ffi;

mod callback;
mod context;
mod error;
mod logger;
mod problem;
mod solver;
mod types;

pub use context::EvaluationContext;
pub use error::{OptimizeErrorKind, OptionErrorKind, Result, UnoError};
pub use ffi::uno_int;
pub use logger::{reset_default_logger_stream, set_default_logger_stream};
pub use problem::Problem;
pub use solver::{available_options, Iterate, OptionValue, Solution, Solver};
pub use types::{
    EvaluationError, IntoEvaluationResult, IntoObjectiveValue, LagrangianSignConvention, OptimizationStatus,
    OptionType, ProblemType, Sense, SolutionStatus, Triangle,
};

/// Version of the Uno library that is linked, as (major, minor, patch).
pub fn version() -> (uno_int, uno_int, uno_int) {
    let (mut major, mut minor, mut patch) = (0, 0, 0);
    // SAFETY: valid output pointers
    unsafe { ffi::uno_get_version(&mut major, &mut minor, &mut patch) };
    (major, minor, patch)
}
