// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_void};
use std::path::Path;
use std::ptr::NonNull;

use crate::callback::{locked, PanicSlot, SolveGuard};
use crate::error::{check_model, check_option, check_result, invalid_argument, Result, UnoError};
use crate::ffi;
use crate::ffi::uno_int;
use crate::logger::{solver_logger_trampoline, SolverLogger};
use crate::problem::Problem;
use crate::types::{OptimizationStatus, OptionType, SolutionStatus};
use crate::OptimizeErrorKind;

/// An acceptable iterate, passed to the solver callbacks (see [`Solver::set_notify_callback`] and
/// [`Solver::set_termination_callback`]).
///
/// The iterate is in the space of the model (no slack or elastic variables), and the multipliers follow the
/// Lagrangian sign convention of the model.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct Iterate<'a> {
    /// Primal variables (length `n`).
    pub primals: &'a [f64],
    /// Multipliers of the variable lower bounds (length `n`).
    pub lower_bound_multipliers: &'a [f64],
    /// Multipliers of the variable upper bounds (length `n`).
    pub upper_bound_multipliers: &'a [f64],
    /// Multipliers of the constraints (length `m`).
    pub constraint_multipliers: &'a [f64],
    /// Objective multiplier (0 in the feasibility restoration phase).
    pub objective_multiplier: f64,
    /// Primal feasibility residual.
    pub primal_feasibility: f64,
    /// Stationarity residual.
    pub stationarity: f64,
    /// Complementarity residual.
    pub complementarity: f64,
}

type NotifyFn<'a> = dyn FnMut(&Iterate<'_>) + 'a;
type TerminationFn<'a> = dyn FnMut(&Iterate<'_>) -> bool + 'a;

// The vectors of the iterate passed to the closures, copied from the iterate handle of the C API (reused from one
// iterate to the next), and the dimensions of the model being solved (the sizes of the vectors)
#[derive(Default)]
struct IterateBuffers {
    number_variables: usize,
    number_constraints: usize,
    primals: Vec<f64>,
    lower_bound_multipliers: Vec<f64>,
    upper_bound_multipliers: Vec<f64>,
    constraint_multipliers: Vec<f64>,
}

// The closures of a solver. Its address is registered as the user_data of the solver callbacks.
#[derive(Default)]
struct SolverCallbacks<'a> {
    notify: Option<Box<NotifyFn<'a>>>,
    termination: Option<Box<TerminationFn<'a>>>,
    buffers: IterateBuffers,
    panic: PanicSlot,
}

/// A value that can be passed to [`Solver::set_option`]: [`uno_int`] (integer option), `f64`, `bool` or `&str`.
pub trait OptionValue: private::Sealed {
    #[doc(hidden)]
    fn set(self, solver: &mut Solver<'_>, name: &str) -> Result<()>;
}

mod private {
    pub trait Sealed {}
    impl Sealed for super::uno_int {}
    impl Sealed for f64 {}
    impl Sealed for bool {}
    impl Sealed for &str {}
    impl Sealed for &String {}
}

impl OptionValue for uno_int {
    fn set(self, solver: &mut Solver<'_>, name: &str) -> Result<()> {
        solver.set_integer_option(name, self)?;
        Ok(())
    }
}

impl OptionValue for f64 {
    fn set(self, solver: &mut Solver<'_>, name: &str) -> Result<()> {
        solver.set_double_option(name, self)?;
        Ok(())
    }
}

impl OptionValue for bool {
    fn set(self, solver: &mut Solver<'_>, name: &str) -> Result<()> {
        solver.set_bool_option(name, self)?;
        Ok(())
    }
}

impl OptionValue for &str {
    fn set(self, solver: &mut Solver<'_>, name: &str) -> Result<()> {
        solver.set_string_option(name, self)?;
        Ok(())
    }
}

impl OptionValue for &String {
    fn set(self, solver: &mut Solver<'_>, name: &str) -> Result<()> {
        solver.set_string_option(name, self)?;
        Ok(())
    }
}

/// The result of an optimization that was carried out, returned by [`Solver::solve`].
///
/// Check [`optimization_status`](Self::optimization_status) and [`solution_status`](Self::solution_status) before
/// using the solution: an optimization that was carried out may still have failed (e.g. iteration limit).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Solution {
    /// Outcome of the optimization.
    pub optimization_status: OptimizationStatus,
    /// Type of the returned point.
    pub solution_status: SolutionStatus,
    /// Objective value at the solution.
    pub objective: f64,
    /// Primal solution (length `n`).
    pub primals: Vec<f64>,
    /// Dual solution associated with the constraints (length `m`), in the Lagrangian sign convention of the model.
    pub constraint_duals: Vec<f64>,
    /// Dual solution associated with the variable lower bounds (length `n`).
    pub lower_bound_duals: Vec<f64>,
    /// Dual solution associated with the variable upper bounds (length `n`).
    pub upper_bound_duals: Vec<f64>,
    /// Values of the constraints at the solution (length `m`).
    pub constraint_values: Vec<f64>,
    /// Primal feasibility residual at the solution.
    pub primal_feasibility: f64,
    /// Stationarity residual at the solution.
    pub stationarity: f64,
    /// Complementarity residual at the solution.
    pub complementarity: f64,
    /// Number of (outer) iterations.
    pub iterations: usize,
    /// Wall-clock time of the solve, in seconds.
    pub wall_clock_time: f64,
    /// Number of objective evaluations.
    pub objective_evaluations: usize,
    /// Number of constraint evaluations.
    pub constraint_evaluations: usize,
    /// Number of objective gradient evaluations.
    pub objective_gradient_evaluations: usize,
    /// Number of constraint Jacobian evaluations.
    pub jacobian_evaluations: usize,
    /// Number of Lagrangian Hessian evaluations.
    pub hessian_evaluations: usize,
    /// Number of subproblems solved.
    pub subproblems_solved: usize,
    /// Description of the optimization method, e.g. "LS Waechter-filter restoration primal-dual interior-point
    /// method with exact Hessian and primal-dual inertia correction".
    pub method_description: String,
}

impl Solution {
    /// Whether the optimization terminated successfully at a feasible KKT point.
    pub fn is_optimal(&self) -> bool {
        self.optimization_status == OptimizationStatus::Success
            && self.solution_status == SolutionStatus::FeasibleKktPoint
    }
}

/// The Uno solver: holds the options, the solver callbacks and the logger stream, and solves [`Problem`]s.
///
/// A solver can solve several problems, one after the other. The options set by the user take precedence over the
/// preset, which takes precedence over the default values.
///
/// The closures of the solver (callbacks, logger stream) may borrow data from their environment (the lifetime `'a`).
pub struct Solver<'a> {
    solver: NonNull<ffi::uno_solver>,
    // owned (Box::into_raw), freed in Drop. Allocated when a solver callback is set
    callbacks: Option<NonNull<SolverCallbacks<'a>>>,
    // owned (Box::into_raw), freed in Drop or when replaced. Set by set_logger_stream
    logger: Option<NonNull<SolverLogger<'a>>>,
}

impl Drop for Solver<'_> {
    fn drop(&mut self) {
        // SAFETY: owned by the Solver; the solver refers to the callbacks and to the logger (its stream is flushed into
        // the logger closure when destroyed), so it is destroyed first. The closures are dropped outside the lock
        // (their Drop may use the API)
        locked(|| unsafe { ffi::uno_destroy_solver(self.solver.as_ptr()) });
        // both are freed, also if the Drop of a closure panics
        let logger = self.logger.take().map(|logger| unsafe { Box::from_raw(logger.as_ptr()) });
        drop(self.callbacks.take().map(|callbacks| unsafe { Box::from_raw(callbacks.as_ptr()) }));
        // a panic of the logger closure while the remaining output was flushed (unless the thread is already
        // panicking: the panic is then dropped)
        if let Some(payload) = logger.and_then(|logger| logger.take_panic()) {
            if !std::thread::panicking() {
                std::panic::resume_unwind(payload);
            }
        }
    }
}

impl std::fmt::Debug for Solver<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Solver").finish_non_exhaustive()
    }
}

impl Default for Solver<'_> {
    fn default() -> Self {
        Self::new()
    }
}

fn to_c_string(value: &str, what: &str) -> Result<CString> {
    CString::new(value).map_err(|_| invalid_argument(format!("{what} contains a NUL byte")))
}

// a path as a C string, without lossy conversion: the bytes of the path on Unix, its UTF-8 encoding elsewhere
fn path_to_c_string(path: &Path) -> Result<CString> {
    #[cfg(unix)]
    let bytes = {
        use std::os::unix::ffi::OsStrExt;
        path.as_os_str().as_bytes()
    };
    #[cfg(not(unix))]
    let bytes = path
        .to_str()
        .ok_or_else(|| invalid_argument(format!("the option file name {} is not valid Unicode", path.display())))?
        .as_bytes();
    CString::new(bytes).map_err(|_| invalid_argument("the option file name contains a NUL byte"))
}

impl<'a> Solver<'a> {
    /// Creates a solver with the default options.
    ///
    /// # Panics
    /// If Uno cannot allocate the solver (out of memory).
    pub fn new() -> Self {
        let mut solver: *mut ffi::uno_solver = std::ptr::null_mut();
        // SAFETY: valid output pointer
        let status = locked(|| unsafe { ffi::uno_create_solver(&mut solver) });
        let solver = NonNull::new(solver)
            .filter(|_| status == ffi::UNO_STATUS_SUCCESS)
            .expect("uno_create_solver failed (out of memory)");
        Self { solver, callbacks: None, logger: None }
    }

    fn as_ptr(&self) -> *mut ffi::uno_solver {
        self.solver.as_ptr()
    }

    // calls a function of the C API with the solver, under the lock. A panic of the logger closure of the solver
    // (stored: it must not unwind into C++) is resumed once the function returns
    fn call<R>(&self, function: impl FnOnce(*mut ffi::uno_solver) -> R) -> R {
        let result = locked(|| function(self.as_ptr()));
        if let Some(logger) = self.logger {
            // SAFETY: owned by the Solver, not accessed by Uno outside a call
            if let Some(payload) = unsafe { logger.as_ref() }.take_panic() {
                std::panic::resume_unwind(payload);
            }
        }
        result
    }

    // drops a logger that the C solver no longer refers to, then resumes a panic of its closure while the remaining
    // output was flushed
    fn drop_logger(logger: Option<Box<SolverLogger<'a>>>) {
        let panic = logger.and_then(|logger| logger.take_panic());
        if let Some(payload) = panic {
            std::panic::resume_unwind(payload);
        }
    }

    // ── options ──────────────────────────────────────────────────────────

    /// Sets an option, whose type is that of `value`: [`uno_int`] (integer option), `f64`, `bool` or `&str`.
    ///
    /// ```no_run
    /// # let mut solver = uno_solver::Solver::new();
    /// solver.set_option("max_iterations", 1000)?;
    /// solver.set_option("primal_tolerance", 1e-6)?;
    /// solver.set_option("print_solution", true)?;
    /// solver.set_option("hessian_model", "exact")?;
    /// # Ok::<(), uno_solver::UnoError>(())
    /// ```
    pub fn set_option(&mut self, name: &str, value: impl OptionValue) -> Result<&mut Self> {
        value.set(self, name)?;
        Ok(self)
    }

    /// Sets an integer option.
    pub fn set_integer_option(&mut self, name: &str, value: uno_int) -> Result<&mut Self> {
        let c_name = to_c_string(name, "the option name")?;
        // SAFETY: valid solver and C string
        check_option(
            self.call(|solver| unsafe { ffi::uno_set_solver_integer_option(solver, c_name.as_ptr(), value) }),
            name,
        )?;
        Ok(self)
    }

    /// Sets a floating-point option.
    pub fn set_double_option(&mut self, name: &str, value: f64) -> Result<&mut Self> {
        let c_name = to_c_string(name, "the option name")?;
        // SAFETY: valid solver and C string
        check_option(
            self.call(|solver| unsafe { ffi::uno_set_solver_double_option(solver, c_name.as_ptr(), value) }),
            name,
        )?;
        Ok(self)
    }

    /// Sets a boolean option.
    pub fn set_bool_option(&mut self, name: &str, value: bool) -> Result<&mut Self> {
        let c_name = to_c_string(name, "the option name")?;
        // SAFETY: valid solver and C string
        check_option(
            self.call(|solver| unsafe { ffi::uno_set_solver_bool_option(solver, c_name.as_ptr(), value) }),
            name,
        )?;
        Ok(self)
    }

    /// Sets a string option. The value of an option with enumerated values (e.g. `hessian_model`) is checked.
    pub fn set_string_option(&mut self, name: &str, value: &str) -> Result<&mut Self> {
        let c_name = to_c_string(name, "the option name")?;
        let c_value = to_c_string(value, "the option value")?;
        // SAFETY: valid solver and C strings (copied by Uno)
        check_option(
            self.call(|solver| unsafe { ffi::uno_set_solver_string_option(solver, c_name.as_ptr(), c_value.as_ptr()) }),
            name,
        )?;
        Ok(self)
    }

    /// Sets a preset, which has Uno mimic an existing solver (e.g. `"ipopt"`, `"filtersqp"`).
    pub fn set_preset(&mut self, preset: &str) -> Result<&mut Self> {
        let c_preset = to_c_string(preset, "the preset name")?;
        // SAFETY: valid solver and C string
        check_option(self.call(|solver| unsafe { ffi::uno_set_solver_preset(solver, c_preset.as_ptr()) }), preset)?;
        Ok(self)
    }

    /// Loads the options of an option file (they overwrite the options already set).
    ///
    /// On Unix, the path is passed to Uno as is (any bytes); elsewhere, it must be valid Unicode.
    pub fn load_option_file(&mut self, path: impl AsRef<Path>) -> Result<&mut Self> {
        let path = path.as_ref();
        let name = path.display().to_string();
        let c_path = path_to_c_string(path)?;
        // SAFETY: valid solver and C string
        check_option(self.call(|solver| unsafe { ffi::uno_load_solver_option_file(solver, c_path.as_ptr()) }), &name)?;
        Ok(self)
    }

    /// Gets the value of an integer option: the value set by the user, otherwise by the preset, otherwise the
    /// default value. After a solve (and until the options are modified), the value used by the solve.
    pub fn get_integer_option(&self, name: &str) -> Result<uno_int> {
        let c_name = to_c_string(name, "the option name")?;
        let mut value: uno_int = 0;
        // SAFETY: valid solver, C string and output pointer
        check_option(
            self.call(|solver| unsafe { ffi::uno_get_solver_integer_option(solver, c_name.as_ptr(), &mut value) }),
            name,
        )?;
        Ok(value)
    }

    /// Gets the value of a floating-point option (see [`get_integer_option`](Self::get_integer_option)).
    pub fn get_double_option(&self, name: &str) -> Result<f64> {
        let c_name = to_c_string(name, "the option name")?;
        let mut value = 0.0;
        // SAFETY: valid solver, C string and output pointer
        check_option(
            self.call(|solver| unsafe { ffi::uno_get_solver_double_option(solver, c_name.as_ptr(), &mut value) }),
            name,
        )?;
        Ok(value)
    }

    /// Gets the value of a boolean option (see [`get_integer_option`](Self::get_integer_option)).
    pub fn get_bool_option(&self, name: &str) -> Result<bool> {
        let c_name = to_c_string(name, "the option name")?;
        let mut value = false;
        // SAFETY: valid solver, C string and output pointer
        check_option(
            self.call(|solver| unsafe { ffi::uno_get_solver_bool_option(solver, c_name.as_ptr(), &mut value) }),
            name,
        )?;
        Ok(value)
    }

    /// Gets the value of a string option (see [`get_integer_option`](Self::get_integer_option)). After a solve, an
    /// option overridden by the solver (e.g. `hessian_model`) has the value used by the solver.
    pub fn get_string_option(&self, name: &str) -> Result<String> {
        let c_name = to_c_string(name, "the option name")?;
        let mut value: *const c_char = std::ptr::null();
        // SAFETY: valid solver, C string and output pointer
        check_option(
            self.call(|solver| unsafe { ffi::uno_get_solver_string_option(solver, c_name.as_ptr(), &mut value) }),
            name,
        )?;
        if value.is_null() {
            return Err(UnoError::Option { kind: crate::OptionErrorKind::Other, name: name.to_owned() });
        }
        // SAFETY: the string is owned by the solver and valid until its options are modified: copied right away
        Ok(unsafe { CStr::from_ptr(value) }.to_string_lossy().into_owned())
    }

    /// Gets the type of an option, or `None` if no option has this name (the option types do not depend on the
    /// solver).
    pub fn option_type(&self, name: &str) -> Option<OptionType> {
        let c_name = CString::new(name).ok()?;
        let mut option_type: uno_int = ffi::UNO_OPTION_TYPE_NOT_FOUND;
        // SAFETY: valid C string and output pointer
        let status = locked(|| unsafe { ffi::uno_get_option_type(c_name.as_ptr(), &mut option_type) });
        if status == ffi::UNO_STATUS_SUCCESS {
            OptionType::from_c(option_type)
        } else {
            None
        }
    }

    // ── solver callbacks ─────────────────────────────────────────────────

    fn solver_callbacks(&mut self) -> Result<&mut SolverCallbacks<'a>> {
        let callbacks = match self.callbacks {
            Some(callbacks) => callbacks,
            None => {
                let callbacks = NonNull::from(Box::leak(Box::<SolverCallbacks<'a>>::default()));
                // stored first, so that it is freed by Drop if the registration fails
                self.callbacks = Some(callbacks);
                // both trampolines are registered: the termination trampoline also stops the solve after a panic in
                // the notification closure
                // SAFETY: valid solver; the callbacks outlive the solver (see Drop); the trampolines match the types
                check_model(
                    self.call(|solver| unsafe {
                        ffi::uno_set_solver_callbacks(
                            solver,
                            Some(notify_trampoline),
                            Some(termination_trampoline),
                            callbacks.as_ptr().cast(),
                        )
                    }),
                    "uno_set_solver_callbacks",
                )?;
                callbacks
            }
        };
        // SAFETY: owned by the Solver; Uno only accesses the callbacks during a solve, which borrows the Solver
        // mutably, so this is the only reference
        Ok(unsafe { &mut *callbacks.as_ptr() })
    }

    /// Sets a closure called at each acceptable iterate (e.g. for monitoring). Replaces the previous one.
    pub fn set_notify_callback<F>(&mut self, notify: F) -> Result<&mut Self>
    where
        F: FnMut(&Iterate<'_>) + 'a,
    {
        self.solver_callbacks()?.notify = Some(Box::new(notify));
        Ok(self)
    }

    /// Sets a closure called at each acceptable iterate, that returns `true` to stop the optimization (which then
    /// terminates with [`OptimizationStatus::UserTermination`]). Replaces the previous one.
    pub fn set_termination_callback<F>(&mut self, termination: F) -> Result<&mut Self>
    where
        F: FnMut(&Iterate<'_>) -> bool + 'a,
    {
        self.solver_callbacks()?.termination = Some(Box::new(termination));
        Ok(self)
    }

    /// Removes the solver callbacks.
    pub fn clear_callbacks(&mut self) -> Result<&mut Self> {
        if self.callbacks.is_some() {
            let callbacks = self.solver_callbacks()?;
            callbacks.notify = None;
            callbacks.termination = None;
        }
        Ok(self)
    }

    // ── logger stream ────────────────────────────────────────────────────

    /// Redirects the output of this solver (iteration logs, warnings of its functions, ...) to a closure, which
    /// receives chunks of text (not necessarily whole lines). Replaces the previous closure. Without a logger stream
    /// of its own, a solver writes to the default logger stream ([`crate::set_default_logger_stream`]).
    ///
    /// Each solver has its own logger stream: the output of solvers used from different threads does not get mixed
    /// up. The closure may use the API: the output it writes to this stream (e.g. a warning of a function of the raw
    /// API) is passed to it once it returns. A solver without stream used by the closure writes to the default stream.
    ///
    /// A panic of the closure is propagated by the function of the solver during which it occurred (e.g.
    /// [`Solver::solve`], [`Solver::set_option`], or the replacement of the closure, which flushes the remaining
    /// output into it), including the drop of the solver unless the thread is already panicking.
    ///
    /// ```no_run
    /// // the closure borrows the log: declared before the solver
    /// let mut log = String::new();
    /// let mut solver = uno_solver::Solver::new();
    /// solver.set_logger_stream(|text| log.push_str(text))?;
    /// # Ok::<(), uno_solver::UnoError>(())
    /// ```
    ///
    /// A log declared after the solver would be dropped first, while the solver may still write to it:
    /// ```compile_fail
    /// let mut solver = uno_solver::Solver::new();
    /// let mut log = String::new();
    /// solver.set_logger_stream(|text| log.push_str(text))?;
    /// # Ok::<(), uno_solver::UnoError>(())
    /// ```
    pub fn set_logger_stream<F>(&mut self, closure: F) -> Result<&mut Self>
    where
        F: FnMut(&str) + 'a,
    {
        let logger = NonNull::from(Box::leak(Box::new(SolverLogger::new(Box::new(closure)))));
        // SAFETY: valid solver; the logger outlives the C stream (see Drop); the trampoline matches the callback type
        // not self.call: a panic of the previous closure is resumed once it is dropped
        let status = locked(|| unsafe {
            ffi::uno_set_solver_logger_stream_callback(
                self.as_ptr(),
                Some(solver_logger_trampoline),
                logger.as_ptr().cast(),
            )
        });
        if status != ffi::UNO_STATUS_SUCCESS {
            // SAFETY: not registered
            drop(unsafe { Box::from_raw(logger.as_ptr()) });
            return Err(UnoError::Model { function: "uno_set_solver_logger_stream_callback", status });
        }
        // the previous C stream was flushed into the previous closure and destroyed: the closure can be dropped
        let previous = self.logger.replace(logger);
        // SAFETY: owned by the Solver, no longer referred to by the C solver
        Self::drop_logger(previous.map(|previous| unsafe { Box::from_raw(previous.as_ptr()) }));
        Ok(self)
    }

    /// Removes the logger stream of this solver: its output goes to the default logger stream.
    pub fn reset_logger_stream(&mut self) -> Result<&mut Self> {
        // SAFETY: valid solver
        check_model(
            // not self.call: a panic of the previous closure is resumed once it is dropped
            locked(|| unsafe { ffi::uno_reset_solver_logger_stream(self.as_ptr()) }),
            "uno_reset_solver_logger_stream",
        )?;
        // SAFETY: owned by the Solver, no longer referred to by the C solver
        Self::drop_logger(self.logger.take().map(|previous| unsafe { Box::from_raw(previous.as_ptr()) }));
        Ok(self)
    }

    // ── solve ────────────────────────────────────────────────────────────

    /// Solves `problem` with the current options.
    ///
    /// Returns an error if the optimization could not be carried out (e.g. a model without objective and
    /// constraints, or options that cannot be resolved). Otherwise, the outcome of the optimization (which may
    /// have failed, e.g. iteration limit) is given by the [`Solution`].
    ///
    /// Solves are serialized: some subproblem solvers (BQPD, MUMPS) have global state, so concurrent solves from
    /// several threads would race. Calling `solve` from a callback during a solve returns
    /// [`UnoError::SolveInProgress`]. The callbacks may
    /// use the API on the solving thread (the lock is reentrant), but a thread spawned by a callback must not use it
    /// while the callback waits for it (e.g. joins it, or a parallel iterator): this deadlocks.
    ///
    /// # Panics
    /// If a closure of the problem or of the solver panicked: the optimization is stopped, and the panic is resumed.
    /// A panic of the logger closure (which does not stop the optimization) is also resumed.
    pub fn solve(&mut self, problem: &mut Problem<'_>) -> Result<Solution> {
        let guard = SolveGuard::acquire()?;
        if let Some(callbacks) = self.callbacks {
            // SAFETY: owned by the Solver, not accessed by Uno outside a solve
            let buffers = unsafe { &mut (*callbacks.as_ptr()).buffers };
            buffers.number_variables = problem.number_variables();
            buffers.number_constraints = problem.number_constraints();
        }
        // SAFETY: valid solver and model, borrowed mutably for the whole optimization
        let status = locked(|| unsafe { ffi::uno_optimize(self.as_ptr(), problem.as_ptr()) });
        drop(guard);

        // a panic in a closure takes precedence over the result
        let model_panic = problem.take_panic();
        let solver_panic = match self.callbacks {
            // SAFETY: owned by the Solver, not accessed by Uno outside a solve
            Some(callbacks) => unsafe { (*callbacks.as_ptr()).panic.take() },
            None => None,
        };
        let logger_panic = match self.logger {
            // SAFETY: owned by the Solver, not accessed by Uno outside a call
            Some(logger) => unsafe { logger.as_ref() }.take_panic(),
            None => None,
        };
        if let Some(payload) = model_panic.or(solver_panic).or(logger_panic) {
            std::panic::resume_unwind(payload);
        }
        if status != ffi::UNO_STATUS_SUCCESS {
            return Err(UnoError::Optimize(OptimizeErrorKind::from_status(status)));
        }
        self.collect_solution(problem.number_variables(), problem.number_constraints())
    }

    fn collect_solution(&self, n: usize, m: usize) -> Result<Solution> {
        // SAFETY (all getters): valid solver and output pointers; the vectors have the sizes of the model (n, m)
        macro_rules! scalar {
            ($getter:ident, $type:ty) => {{
                let mut value: $type = Default::default();
                check_result(self.call(|solver| unsafe { ffi::$getter(solver, &mut value) }), stringify!($getter))?;
                value
            }};
        }
        macro_rules! vector {
            ($getter:ident, $size:expr) => {{
                let mut values = vec![0.0; $size];
                // the size fits in uno_int: it was converted when the model was created
                let size = $size as uno_int;
                check_result(
                    self.call(|solver| unsafe { ffi::$getter(solver, size, values.as_mut_ptr()) }),
                    stringify!($getter),
                )?;
                values
            }};
        }
        let count = |value: uno_int| usize::try_from(value).unwrap_or(0);

        let mut description: *const c_char = std::ptr::null();
        check_result(
            self.call(|solver| unsafe { ffi::uno_get_method_description(solver, &mut description) }),
            "uno_get_method_description",
        )?;
        let method_description = if description.is_null() {
            String::new()
        } else {
            // SAFETY: owned by the solver, valid until the next solve: copied right away
            unsafe { CStr::from_ptr(description) }.to_string_lossy().into_owned()
        };

        Ok(Solution {
            optimization_status: OptimizationStatus::from_c(scalar!(uno_get_optimization_status, uno_int)),
            solution_status: SolutionStatus::from_c(scalar!(uno_get_solution_status, uno_int)),
            objective: scalar!(uno_get_solution_objective, f64),
            primals: vector!(uno_get_primal_solution, n),
            constraint_duals: vector!(uno_get_constraint_dual_solution, m),
            lower_bound_duals: vector!(uno_get_lower_bound_dual_solution, n),
            upper_bound_duals: vector!(uno_get_upper_bound_dual_solution, n),
            constraint_values: vector!(uno_get_solution_constraints, m),
            primal_feasibility: scalar!(uno_get_solution_primal_feasibility, f64),
            stationarity: scalar!(uno_get_solution_stationarity, f64),
            complementarity: scalar!(uno_get_solution_complementarity, f64),
            iterations: count(scalar!(uno_get_number_iterations, uno_int)),
            wall_clock_time: scalar!(uno_get_solve_time, f64),
            objective_evaluations: count(scalar!(uno_get_number_objective_evaluations, uno_int)),
            constraint_evaluations: count(scalar!(uno_get_number_constraint_evaluations, uno_int)),
            objective_gradient_evaluations: count(scalar!(uno_get_number_objective_gradient_evaluations, uno_int)),
            jacobian_evaluations: count(scalar!(uno_get_number_jacobian_evaluations, uno_int)),
            hessian_evaluations: count(scalar!(uno_get_number_hessian_evaluations, uno_int)),
            subproblems_solved: count(scalar!(uno_get_number_subproblems_solved, uno_int)),
            method_description,
        })
    }
}

/// Lists the options of Uno, with their types (sorted by name).
pub fn available_options() -> Vec<(String, OptionType)> {
    // SAFETY: the indices are in 0..uno_get_number_options(); valid output pointers. The names are owned by Uno and
    // valid until the end of the program
    locked(|| unsafe {
        let number_options = ffi::uno_get_number_options();
        let mut options = Vec::with_capacity(usize::try_from(number_options).unwrap_or(0));
        for index in 0..number_options {
            let mut name: *const c_char = std::ptr::null();
            let mut option_type: uno_int = ffi::UNO_OPTION_TYPE_NOT_FOUND;
            if ffi::uno_get_option(index, &mut name, &mut option_type) != ffi::UNO_STATUS_SUCCESS || name.is_null() {
                continue;
            }
            if let Some(option_type) = OptionType::from_c(option_type) {
                options.push((CStr::from_ptr(name).to_string_lossy().into_owned(), option_type));
            }
        }
        options
    })
}

// ─────────────────────────────────────────────────────────────────────────
// Trampolines of the solver callbacks.
//
// SAFETY: Uno calls them during uno_optimize with the user_data registered in Solver::solver_callbacks, which points
// to the SolverCallbacks owned by the Solver. Solver::solve borrows the Solver mutably for the duration of
// uno_optimize, so the &mut SolverCallbacks is unique.
// ─────────────────────────────────────────────────────────────────────────

// copies the vectors of the iterate handle into the buffers, and builds the Iterate passed to the closures. The
// vectors have the dimensions of the model being solved, stored in the buffers by Solver::solve. The queries fail only
// with a null pointer or a wrong size: a vector that cannot be queried is left empty
unsafe fn make_iterate<'b>(iterate: *const ffi::uno_iterate, buffers: &'b mut IterateBuffers) -> Iterate<'b> {
    let (n, m) = (buffers.number_variables, buffers.number_constraints);
    let fill = |buffer: &mut Vec<f64>,
                size: usize,
                getter: unsafe extern "C" fn(*const ffi::uno_iterate, uno_int, *mut f64) -> uno_int| {
        buffer.clear();
        buffer.resize(size, 0.0);
        // the size fits in uno_int: it was converted when the model was created
        if getter(iterate, size as uno_int, buffer.as_mut_ptr()) != ffi::UNO_STATUS_SUCCESS {
            buffer.clear();
        }
    };
    fill(&mut buffers.primals, n, ffi::uno_iterate_get_primals);
    fill(&mut buffers.lower_bound_multipliers, n, ffi::uno_iterate_get_lower_bound_multipliers);
    fill(&mut buffers.upper_bound_multipliers, n, ffi::uno_iterate_get_upper_bound_multipliers);
    fill(&mut buffers.constraint_multipliers, m, ffi::uno_iterate_get_constraint_multipliers);
    let scalar = |getter: unsafe extern "C" fn(*const ffi::uno_iterate, *mut f64) -> uno_int| {
        let mut value = f64::NAN;
        if getter(iterate, &mut value) != ffi::UNO_STATUS_SUCCESS {
            value = f64::NAN;
        }
        value
    };
    Iterate {
        primals: &buffers.primals,
        lower_bound_multipliers: &buffers.lower_bound_multipliers,
        upper_bound_multipliers: &buffers.upper_bound_multipliers,
        constraint_multipliers: &buffers.constraint_multipliers,
        objective_multiplier: scalar(ffi::uno_iterate_get_objective_multiplier),
        primal_feasibility: scalar(ffi::uno_iterate_get_primal_feasibility),
        stationarity: scalar(ffi::uno_iterate_get_stationarity),
        complementarity: scalar(ffi::uno_iterate_get_complementarity),
    }
}

unsafe extern "C" fn notify_trampoline(iterate: *const ffi::uno_iterate, user_data: *mut c_void) {
    let callbacks = &mut *user_data.cast::<SolverCallbacks>();
    let SolverCallbacks { notify, buffers, panic, .. } = callbacks;
    if let Some(notify) = notify.as_mut() {
        panic.run((), || notify(&make_iterate(iterate, buffers)));
    }
}

unsafe extern "C" fn termination_trampoline(iterate: *const ffi::uno_iterate, user_data: *mut c_void) -> uno_int {
    let callbacks = &mut *user_data.cast::<SolverCallbacks>();
    // stop after a panic in a solver closure
    if callbacks.panic.is_set() {
        return 1;
    }
    let SolverCallbacks { termination, buffers, panic, .. } = callbacks;
    match termination.as_mut() {
        Some(termination) => uno_int::from(panic.run(true, || termination(&make_iterate(iterate, buffers)))),
        None => 0,
    }
}
