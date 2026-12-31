// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

use std::ffi::CString;
use std::os::raw::c_void;
use std::ptr::NonNull;

use crate::callback::{locked, slice, slice_mut, PanicPayload, PanicSlot};
use crate::context::{drop_workspace, EvaluationContext};
use crate::error::{check_model, invalid_argument, Result, UnoError};
use crate::ffi;
use crate::ffi::uno_int;
use crate::types::{
    EvaluationError, IntoEvaluationResult, IntoObjectiveValue, LagrangianSignConvention, ProblemType, Sense, Triangle,
};

type EvaluationResult = std::result::Result<(), EvaluationError>;
// every closure receives the evaluation context of the point as its last argument
type Context<'c> = &'c mut EvaluationContext;
type ObjectiveFn<'a> = dyn FnMut(&[f64], Context) -> std::result::Result<f64, EvaluationError> + 'a;
type VectorFn<'a> = dyn FnMut(&[f64], &mut [f64], Context) -> EvaluationResult + 'a;
type HessianFn<'a> = dyn FnMut(&[f64], f64, &[f64], &mut [f64], Context) -> EvaluationResult + 'a;
type JacobianOperatorFn<'a> = dyn FnMut(&[f64], &[f64], &mut [f64], Context) -> EvaluationResult + 'a;
type HessianOperatorFn<'a> = dyn FnMut(&[f64], f64, &[f64], &[f64], &mut [f64], Context) -> EvaluationResult + 'a;

// The closures of a model. Its address is registered as the user_data of the C model.
#[derive(Default)]
struct ModelCallbacks<'a> {
    objective: Option<Box<ObjectiveFn<'a>>>,
    objective_gradient: Option<Box<VectorFn<'a>>>,
    constraints: Option<Box<VectorFn<'a>>>,
    jacobian: Option<Box<VectorFn<'a>>>,
    hessian: Option<Box<HessianFn<'a>>>,
    jacobian_operator: Option<Box<JacobianOperatorFn<'a>>>,
    jacobian_transposed_operator: Option<Box<JacobianOperatorFn<'a>>>,
    hessian_operator: Option<Box<HessianOperatorFn<'a>>>,
    panic: PanicSlot,
}

/// An optimization model described by Rust closures, to be solved with [`crate::Solver::solve`].
///
/// The model has `n` variables (fixed at creation) and `m` constraints (`m = 0` until
/// [`set_constraints`](Self::set_constraints) is called). All the vectors passed to the closures are slices of the
/// appropriate lengths, and all the indices are 0-based.
///
/// The closures may borrow data from their environment (the lifetime `'a`): no `'static` bound, no `Rc`. They are
/// owned by the `Problem` and dropped with it.
///
/// Each closure either returns its value directly (`f64` for the objective, `()` for the closures that fill an
/// output slice), or a `Result` whose error is an [`EvaluationError`] if the evaluation may fail. A panic in a
/// closure stops the optimization and is propagated by [`crate::Solver::solve`].
///
/// Every closure receives as its last argument the [`EvaluationContext`] of the evaluated point (see its
/// documentation); the signatures below omit it.
///
/// The setters check their arguments (lengths, sparsity indices) and return an error if they are invalid: the
/// indices are not checked by the C API, and invalid indices would corrupt the memory of Uno.
pub struct Problem<'a> {
    model: NonNull<ffi::uno_model>,
    number_variables: usize,
    number_constraints: usize,
    // owned (Box::into_raw), freed in Drop. A raw pointer, not a Box: Uno accesses the closures through user_data,
    // which must not be invalidated by the accesses of the setters
    callbacks: NonNull<ModelCallbacks<'a>>,
}

impl Drop for Problem<'_> {
    fn drop(&mut self) {
        // SAFETY: the model and the callbacks are owned by the Problem; the model refers to the callbacks, so it is
        // destroyed first. The closures are dropped outside the lock (their Drop may use the API)
        locked(|| unsafe { ffi::uno_destroy_model(self.model.as_ptr()) });
        drop(unsafe { Box::from_raw(self.callbacks.as_ptr()) });
    }
}

impl std::fmt::Debug for Problem<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Problem")
            .field("number_variables", &self.number_variables)
            .field("number_constraints", &self.number_constraints)
            .finish_non_exhaustive()
    }
}

fn to_uno_int(value: usize, what: &str) -> Result<uno_int> {
    uno_int::try_from(value).map_err(|_| invalid_argument(format!("{what} ({value}) is too large")))
}

fn check_length(values: &[f64], expected: usize, what: &str) -> Result<()> {
    if values.len() == expected {
        Ok(())
    } else {
        Err(invalid_argument(format!("{what} has length {} instead of {expected}", values.len())))
    }
}

fn check_index(index: usize, size: usize, what: &str) -> Result<uno_int> {
    if index < size {
        to_uno_int(index, what)
    } else {
        Err(invalid_argument(format!("{what} {index} is out of range (size {size})")))
    }
}

// checks a sparsity pattern in COOrdinate format and converts it to uno_int
fn convert_sparsity(
    rows: &[usize],
    columns: &[usize],
    number_rows: usize,
    number_columns: usize,
    what: &str,
) -> Result<(Vec<uno_int>, Vec<uno_int>)> {
    if rows.len() != columns.len() {
        return Err(invalid_argument(format!(
            "{what}: {} row indices but {} column indices",
            rows.len(),
            columns.len()
        )));
    }
    to_uno_int(rows.len(), "the number of nonzeros")?;
    let mut uno_rows = Vec::with_capacity(rows.len());
    let mut uno_columns = Vec::with_capacity(columns.len());
    for (&row, &column) in rows.iter().zip(columns) {
        uno_rows.push(check_index(row, number_rows, &format!("{what}: row index"))?);
        uno_columns.push(check_index(column, number_columns, &format!("{what}: column index"))?);
    }
    Ok((uno_rows, uno_columns))
}

fn to_c_string(value: &str, what: &str) -> Result<CString> {
    CString::new(value).map_err(|_| invalid_argument(format!("{what} contains a NUL byte")))
}

impl<'a> Problem<'a> {
    /// Creates a model with `n = lower_bounds.len()` variables and the given bounds, no objective, and no
    /// constraints.
    ///
    /// Use `f64::NEG_INFINITY` / `f64::INFINITY` for unbounded variables (bounds whose magnitude is at least 1e20
    /// are infinite).
    pub fn new(problem_type: ProblemType, lower_bounds: &[f64], upper_bounds: &[f64]) -> Result<Self> {
        check_length(upper_bounds, lower_bounds.len(), "the upper bound vector")?;
        let mut problem = Self::unbounded(problem_type, lower_bounds.len())?;
        problem.set_variables_lower_bounds(lower_bounds)?;
        problem.set_variables_upper_bounds(upper_bounds)?;
        Ok(problem)
    }

    /// Creates a model with `number_variables` variables without bounds, no objective, and no constraints
    /// (`uno_create_unconstrained_model`).
    pub fn unbounded(problem_type: ProblemType, number_variables: usize) -> Result<Self> {
        if number_variables == 0 {
            return Err(invalid_argument("the model must have at least one variable"));
        }
        let n = to_uno_int(number_variables, "the number of variables")?;
        let mut model: *mut ffi::uno_model = std::ptr::null_mut();
        // SAFETY: plain integers and a valid output pointer
        check_model(
            locked(|| unsafe {
                ffi::uno_create_unconstrained_model(problem_type.to_c(), n, ffi::UNO_ZERO_BASED_INDEXING, &mut model)
            }),
            "uno_create_unconstrained_model",
        )?;
        let model = NonNull::new(model)
            .ok_or(UnoError::Model { function: "uno_create_unconstrained_model", status: ffi::UNO_STATUS_ERROR })?;
        let callbacks = NonNull::from(Box::leak(Box::<ModelCallbacks<'a>>::default()));
        let problem = Self { model, number_variables, number_constraints: 0, callbacks };
        // SAFETY: the callbacks outlive the model (see Drop)
        check_model(
            locked(|| unsafe { ffi::uno_set_user_data(problem.model.as_ptr(), callbacks.as_ptr().cast()) }),
            "uno_set_user_data",
        )?;
        // SAFETY: valid model; the destructor matches the callback type
        check_model(
            locked(|| unsafe {
                ffi::uno_set_evaluation_workspace_destructor(problem.model.as_ptr(), Some(workspace_destructor))
            }),
            "uno_set_evaluation_workspace_destructor",
        )?;
        Ok(problem)
    }

    /// Number of variables `n`.
    pub fn number_variables(&self) -> usize {
        self.number_variables
    }

    /// Number of constraints `m` (0 until [`set_constraints`](Self::set_constraints) is called).
    pub fn number_constraints(&self) -> usize {
        self.number_constraints
    }

    pub(crate) fn as_ptr(&self) -> *mut ffi::uno_model {
        self.model.as_ptr()
    }

    fn callbacks(&mut self) -> &mut ModelCallbacks<'a> {
        // SAFETY: owned by the Problem; Uno only accesses the callbacks during a solve, which borrows the Problem
        // mutably, so this is the only reference
        unsafe { self.callbacks.as_mut() }
    }

    pub(crate) fn take_panic(&mut self) -> Option<PanicPayload> {
        self.callbacks().panic.take()
    }

    /// Sets the name of the model (used e.g. in the logs).
    pub fn set_name(&mut self, name: &str) -> Result<&mut Self> {
        let name = to_c_string(name, "the model name")?;
        // SAFETY: valid model and C string (copied by Uno)
        check_model(locked(|| unsafe { ffi::uno_set_model_name(self.as_ptr(), name.as_ptr()) }), "uno_set_model_name")?;
        Ok(self)
    }

    /// Sets the objective function and its (dense) gradient.
    ///
    /// * `objective(x)` returns f(x), as an `f64` or a `Result<f64, EvaluationError>`;
    /// * `gradient(x, g)` fills the gradient `g` (length `n`), and returns `()` or a `Result<(), EvaluationError>`.
    ///
    /// ```no_run
    /// # use uno_solver::{Problem, ProblemType, Sense};
    /// # let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2)?;
    /// problem.set_objective(
    ///     Sense::Minimize,
    ///     |x, _context| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
    ///     |x, gradient, _context| {
    ///         gradient[0] = -400.0 * x[0] * (x[1] - x[0] * x[0]) - 2.0 * (1.0 - x[0]);
    ///         gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
    ///     },
    /// )?;
    /// # Ok::<(), uno_solver::UnoError>(())
    /// ```
    pub fn set_objective<F, R, G, S>(&mut self, sense: Sense, mut objective: F, mut gradient: G) -> Result<&mut Self>
    where
        F: FnMut(&[f64], &mut EvaluationContext) -> R + 'a,
        R: IntoObjectiveValue,
        G: FnMut(&[f64], &mut [f64], &mut EvaluationContext) -> S + 'a,
        S: IntoEvaluationResult,
    {
        // SAFETY: valid model; the trampolines match the callback types
        check_model(
            locked(|| unsafe {
                ffi::uno_set_objective(
                    self.as_ptr(),
                    sense.to_c(),
                    Some(objective_trampoline),
                    Some(objective_gradient_trampoline),
                )
            }),
            "uno_set_objective",
        )?;
        let callbacks = self.callbacks();
        callbacks.objective = Some(Box::new(move |x, context| objective(x, context).into_objective_value()));
        callbacks.objective_gradient =
            Some(Box::new(move |x, g, context| gradient(x, g, context).into_evaluation_result()));
        Ok(self)
    }

    /// Sets `m = lower_bounds.len()` constraints `lower_bounds ≤ c(x) ≤ upper_bounds`, and their sparse Jacobian.
    ///
    /// * `constraints(x, c)` fills `c` (length `m`);
    /// * the Jacobian sparsity pattern is given in COOrdinate format by `jacobian_rows` / `jacobian_columns`
    ///   (0-based, row indices in `0..m`, column indices in `0..n`);
    /// * `jacobian(x, values)` fills `values` (length `nnz`) in the order of the sparsity pattern.
    ///
    /// Both closures return `()` or a `Result<(), EvaluationError>`. Use `f64::NEG_INFINITY` / `f64::INFINITY` for
    /// one-sided constraints; equality constraints have equal bounds. The initial dual iterate is reset to 0.
    pub fn set_constraints<C, S, J, T>(
        &mut self,
        mut constraints: C,
        lower_bounds: &[f64],
        upper_bounds: &[f64],
        jacobian_rows: &[usize],
        jacobian_columns: &[usize],
        mut jacobian: J,
    ) -> Result<&mut Self>
    where
        C: FnMut(&[f64], &mut [f64], &mut EvaluationContext) -> S + 'a,
        S: IntoEvaluationResult,
        J: FnMut(&[f64], &mut [f64], &mut EvaluationContext) -> T + 'a,
        T: IntoEvaluationResult,
    {
        let number_constraints = lower_bounds.len();
        if number_constraints == 0 {
            return Err(invalid_argument("the model must have at least one constraint"));
        }
        check_length(upper_bounds, number_constraints, "the constraint upper bound vector")?;
        let m = to_uno_int(number_constraints, "the number of constraints")?;
        let (rows, columns) =
            convert_sparsity(jacobian_rows, jacobian_columns, number_constraints, self.number_variables, "Jacobian")?;
        // SAFETY: valid model; the arrays have the lengths given to Uno (which copies them); the trampolines match
        // the callback types
        check_model(
            locked(|| unsafe {
                ffi::uno_set_constraints(
                    self.as_ptr(),
                    m,
                    Some(constraints_trampoline),
                    lower_bounds.as_ptr(),
                    upper_bounds.as_ptr(),
                    rows.len() as uno_int,
                    rows.as_ptr(),
                    columns.as_ptr(),
                    Some(jacobian_trampoline),
                )
            }),
            "uno_set_constraints",
        )?;
        self.number_constraints = number_constraints;
        let callbacks = self.callbacks();
        callbacks.constraints =
            Some(Box::new(move |x, c, context| constraints(x, c, context).into_evaluation_result()));
        callbacks.jacobian =
            Some(Box::new(move |x, values, context| jacobian(x, values, context).into_evaluation_result()));
        Ok(self)
    }

    /// Sets the sparse Lagrangian Hessian ∇²ₓₓL(x, y) = ρ∇²f(x) ∓ Σ yⱼ∇²cⱼ(x) (the sign depends on the
    /// [`LagrangianSignConvention`]).
    ///
    /// * the sparsity pattern is given in COOrdinate format by `rows` / `columns` (0-based, in `0..n`), for the
    ///   `triangle` part (row ≥ column for [`Triangle::Lower`], row ≤ column for [`Triangle::Upper`]). An entry given
    ///   in the other triangle is mirrored (the matrix is symmetric), but a pattern that contains both an off-diagonal
    ///   entry and its mirror is rejected: Uno would sum them (both triangles given);
    /// * `hessian(x, objective_multiplier, multipliers, values)` fills `values` (length `nnz`) in the order of the
    ///   sparsity pattern; `multipliers` has length `m`. It returns `()` or a `Result<(), EvaluationError>`.
    ///
    /// The Hessian is used when the option `hessian_model` is `exact`. An empty sparsity pattern is the zero matrix.
    pub fn set_lagrangian_hessian<H, S>(
        &mut self,
        triangle: Triangle,
        rows: &[usize],
        columns: &[usize],
        mut hessian: H,
    ) -> Result<&mut Self>
    where
        H: FnMut(&[f64], f64, &[f64], &mut [f64], &mut EvaluationContext) -> S + 'a,
        S: IntoEvaluationResult,
    {
        let n = self.number_variables;
        let (uno_rows, uno_columns) = convert_sparsity(rows, columns, n, n, "Hessian")?;
        // an entry in the other triangle is mirrored by Uno: an off-diagonal entry given with its mirror would be summed
        // with it (both triangles given)
        let entries: std::collections::HashSet<(usize, usize)> =
            rows.iter().copied().zip(columns.iter().copied()).collect();
        if let Some((row, column)) =
            entries.iter().find(|&&(row, column)| row < column && entries.contains(&(column, row)))
        {
            return Err(invalid_argument(format!(
                "Hessian: the entries ({row}, {column}) and ({column}, {row}) are both given: give one triangle only"
            )));
        }
        // SAFETY: valid model; the arrays have the length given to Uno (which copies them); the trampoline matches
        // the callback type
        check_model(
            locked(|| unsafe {
                ffi::uno_set_lagrangian_hessian(
                    self.as_ptr(),
                    uno_rows.len() as uno_int,
                    triangle.to_c(),
                    uno_rows.as_ptr(),
                    uno_columns.as_ptr(),
                    Some(hessian_trampoline),
                )
            }),
            "uno_set_lagrangian_hessian",
        )?;
        self.callbacks().hessian = Some(Box::new(move |x, rho, y, values, context| {
            hessian(x, rho, y, values, context).into_evaluation_result()
        }));
        Ok(self)
    }

    /// Sets the Jacobian operator: `operator(x, v, result)` computes the Jacobian-vector product
    /// `result = J(x) v` (`v` of length `n`, `result` of length `m`).
    pub fn set_jacobian_operator<O, S>(&mut self, mut operator: O) -> Result<&mut Self>
    where
        O: FnMut(&[f64], &[f64], &mut [f64], &mut EvaluationContext) -> S + 'a,
        S: IntoEvaluationResult,
    {
        // SAFETY: valid model; the trampoline matches the callback type
        check_model(
            locked(|| unsafe { ffi::uno_set_jacobian_operator(self.as_ptr(), Some(jacobian_operator_trampoline)) }),
            "uno_set_jacobian_operator",
        )?;
        self.callbacks().jacobian_operator =
            Some(Box::new(move |x, v, result, context| operator(x, v, result, context).into_evaluation_result()));
        Ok(self)
    }

    /// Sets the transposed Jacobian operator: `operator(x, v, result)` computes the product
    /// `result = J(x)ᵀ v` (`v` of length `m`, `result` of length `n`).
    pub fn set_jacobian_transposed_operator<O, S>(&mut self, mut operator: O) -> Result<&mut Self>
    where
        O: FnMut(&[f64], &[f64], &mut [f64], &mut EvaluationContext) -> S + 'a,
        S: IntoEvaluationResult,
    {
        // SAFETY: valid model; the trampoline matches the callback type
        check_model(
            locked(|| unsafe {
                ffi::uno_set_jacobian_transposed_operator(self.as_ptr(), Some(jacobian_transposed_operator_trampoline))
            }),
            "uno_set_jacobian_transposed_operator",
        )?;
        self.callbacks().jacobian_transposed_operator =
            Some(Box::new(move |x, v, result, context| operator(x, v, result, context).into_evaluation_result()));
        Ok(self)
    }

    /// Sets the Lagrangian Hessian operator: `operator(x, objective_multiplier, multipliers, v, result)` computes the
    /// Hessian-vector product `result = ∇²ₓₓL(x, y) v` (`multipliers` of length `m`, `v` and `result` of length `n`).
    /// The operator may be given without [`set_lagrangian_hessian`](Self::set_lagrangian_hessian) (matrix-free).
    pub fn set_lagrangian_hessian_operator<O, S>(&mut self, mut operator: O) -> Result<&mut Self>
    where
        O: FnMut(&[f64], f64, &[f64], &[f64], &mut [f64], &mut EvaluationContext) -> S + 'a,
        S: IntoEvaluationResult,
    {
        // SAFETY: valid model; the trampoline matches the callback type
        check_model(
            locked(|| unsafe {
                ffi::uno_set_lagrangian_hessian_operator(self.as_ptr(), Some(hessian_operator_trampoline))
            }),
            "uno_set_lagrangian_hessian_operator",
        )?;
        self.callbacks().hessian_operator = Some(Box::new(move |x, rho, y, v, result, context| {
            operator(x, rho, y, v, result, context).into_evaluation_result()
        }));
        Ok(self)
    }

    /// Sets the sign convention of the Lagrangian (default: [`LagrangianSignConvention::Negative`]). It applies to
    /// the multipliers passed to the Hessian closures, the initial dual iterate and the dual solution.
    pub fn set_lagrangian_sign_convention(&mut self, convention: LagrangianSignConvention) -> Result<&mut Self> {
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_lagrangian_sign_convention(self.as_ptr(), convention.to_c()) }),
            "uno_set_lagrangian_sign_convention",
        )?;
        Ok(self)
    }

    /// Sets the lower bounds of the variables (length `n`).
    pub fn set_variables_lower_bounds(&mut self, lower_bounds: &[f64]) -> Result<&mut Self> {
        check_length(lower_bounds, self.number_variables, "the lower bound vector")?;
        // SAFETY: valid model; the slice has length n
        check_model(
            locked(|| unsafe { ffi::uno_set_variables_lower_bounds(self.as_ptr(), lower_bounds.as_ptr()) }),
            "uno_set_variables_lower_bounds",
        )?;
        Ok(self)
    }

    /// Sets the upper bounds of the variables (length `n`).
    pub fn set_variables_upper_bounds(&mut self, upper_bounds: &[f64]) -> Result<&mut Self> {
        check_length(upper_bounds, self.number_variables, "the upper bound vector")?;
        // SAFETY: valid model; the slice has length n
        check_model(
            locked(|| unsafe { ffi::uno_set_variables_upper_bounds(self.as_ptr(), upper_bounds.as_ptr()) }),
            "uno_set_variables_upper_bounds",
        )?;
        Ok(self)
    }

    /// Sets the lower bound of the variable `index`.
    pub fn set_variable_lower_bound(&mut self, index: usize, lower_bound: f64) -> Result<&mut Self> {
        let index = check_index(index, self.number_variables, "variable index")?;
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_variable_lower_bound(self.as_ptr(), index, lower_bound) }),
            "uno_set_variable_lower_bound",
        )?;
        Ok(self)
    }

    /// Sets the upper bound of the variable `index`.
    pub fn set_variable_upper_bound(&mut self, index: usize, upper_bound: f64) -> Result<&mut Self> {
        let index = check_index(index, self.number_variables, "variable index")?;
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_variable_upper_bound(self.as_ptr(), index, upper_bound) }),
            "uno_set_variable_upper_bound",
        )?;
        Ok(self)
    }

    /// Sets the lower bounds of the constraints (length `m`).
    pub fn set_constraints_lower_bounds(&mut self, lower_bounds: &[f64]) -> Result<&mut Self> {
        check_length(lower_bounds, self.number_constraints, "the constraint lower bound vector")?;
        // SAFETY: valid model; the slice has length m
        check_model(
            locked(|| unsafe { ffi::uno_set_constraints_lower_bounds(self.as_ptr(), lower_bounds.as_ptr()) }),
            "uno_set_constraints_lower_bounds",
        )?;
        Ok(self)
    }

    /// Sets the upper bounds of the constraints (length `m`).
    pub fn set_constraints_upper_bounds(&mut self, upper_bounds: &[f64]) -> Result<&mut Self> {
        check_length(upper_bounds, self.number_constraints, "the constraint upper bound vector")?;
        // SAFETY: valid model; the slice has length m
        check_model(
            locked(|| unsafe { ffi::uno_set_constraints_upper_bounds(self.as_ptr(), upper_bounds.as_ptr()) }),
            "uno_set_constraints_upper_bounds",
        )?;
        Ok(self)
    }

    /// Sets the lower bound of the constraint `index`.
    pub fn set_constraint_lower_bound(&mut self, index: usize, lower_bound: f64) -> Result<&mut Self> {
        let index = check_index(index, self.number_constraints, "constraint index")?;
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_constraint_lower_bound(self.as_ptr(), index, lower_bound) }),
            "uno_set_constraint_lower_bound",
        )?;
        Ok(self)
    }

    /// Sets the upper bound of the constraint `index`.
    pub fn set_constraint_upper_bound(&mut self, index: usize, upper_bound: f64) -> Result<&mut Self> {
        let index = check_index(index, self.number_constraints, "constraint index")?;
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_constraint_upper_bound(self.as_ptr(), index, upper_bound) }),
            "uno_set_constraint_upper_bound",
        )?;
        Ok(self)
    }

    /// Sets the initial primal iterate (length `n`; default: 0).
    pub fn set_initial_primal_iterate(&mut self, x0: &[f64]) -> Result<&mut Self> {
        check_length(x0, self.number_variables, "the initial primal iterate")?;
        // SAFETY: valid model; the slice has length n
        check_model(
            locked(|| unsafe { ffi::uno_set_initial_primal_iterate(self.as_ptr(), x0.as_ptr()) }),
            "uno_set_initial_primal_iterate",
        )?;
        Ok(self)
    }

    /// Sets the initial dual iterate, i.e. the constraint multipliers (length `m`; default: 0). It is reset by
    /// [`set_constraints`](Self::set_constraints).
    pub fn set_initial_dual_iterate(&mut self, y0: &[f64]) -> Result<&mut Self> {
        check_length(y0, self.number_constraints, "the initial dual iterate")?;
        if y0.is_empty() {
            return Ok(self);
        }
        // SAFETY: valid model; the slice has length m
        check_model(
            locked(|| unsafe { ffi::uno_set_initial_dual_iterate(self.as_ptr(), y0.as_ptr()) }),
            "uno_set_initial_dual_iterate",
        )?;
        Ok(self)
    }

    /// Sets one component of the initial primal iterate.
    pub fn set_initial_primal_component(&mut self, index: usize, value: f64) -> Result<&mut Self> {
        let index = check_index(index, self.number_variables, "variable index")?;
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_initial_primal_iterate_component(self.as_ptr(), index, value) }),
            "uno_set_initial_primal_iterate_component",
        )?;
        Ok(self)
    }

    /// Sets one component of the initial dual iterate.
    pub fn set_initial_dual_component(&mut self, index: usize, value: f64) -> Result<&mut Self> {
        let index = check_index(index, self.number_constraints, "constraint index")?;
        // SAFETY: valid model
        check_model(
            locked(|| unsafe { ffi::uno_set_initial_dual_iterate_component(self.as_ptr(), index, value) }),
            "uno_set_initial_dual_iterate_component",
        )?;
        Ok(self)
    }
}

// ─────────────────────────────────────────────────────────────────────────
// Trampolines: the C callbacks registered in the model. They recover the closures from user_data.
//
// SAFETY (all trampolines): Uno calls them during uno_optimize with the user_data registered in Problem::new, which
// points to the ModelCallbacks owned by the Problem. Solver::solve borrows the Problem mutably for the duration of
// uno_optimize, and Uno calls the callbacks sequentially, so the &mut ModelCallbacks is unique. The vectors have the
// lengths given by Uno (empty vectors may be null).
// ─────────────────────────────────────────────────────────────────────────

unsafe fn model_callbacks<'b>(user_data: *mut c_void) -> &'b mut ModelCallbacks<'b> {
    &mut *user_data.cast::<ModelCallbacks<'b>>()
}

// a callback registered in C without its closure (cannot happen: the closures are stored right after registration,
// and the C functions do not call back)
fn missing_closure() -> EvaluationResult {
    Err(EvaluationError::Terminate)
}

// an evaluation without context (cannot happen: Uno passes the context of every evaluated point)
fn missing_context() -> uno_int {
    EvaluationError::Terminate.to_c()
}

// drops the workspace of an evaluation context destroyed by Uno (attached by EvaluationContext::set_workspace)
unsafe extern "C" fn workspace_destructor(workspace: *mut c_void, user_data: *mut c_void) {
    let callbacks = model_callbacks(user_data);
    callbacks.panic.run_always(|| drop_workspace(workspace));
}

unsafe extern "C" fn objective_trampoline(
    number_variables: uno_int,
    x: *const f64,
    objective_value: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let x = slice(x, number_variables);
    let ModelCallbacks { objective, panic, .. } = callbacks;
    panic.evaluate(|| match objective.as_mut() {
        Some(objective) => {
            let value = objective(x, &mut context)?;
            *objective_value = value;
            Ok(())
        }
        None => missing_closure(),
    })
}

unsafe extern "C" fn objective_gradient_trampoline(
    number_variables: uno_int,
    x: *const f64,
    gradient: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let (x, gradient) = (slice(x, number_variables), slice_mut(gradient, number_variables));
    let ModelCallbacks { objective_gradient, panic, .. } = callbacks;
    panic.evaluate(|| objective_gradient.as_mut().map_or_else(missing_closure, |f| f(x, gradient, &mut context)))
}

unsafe extern "C" fn constraints_trampoline(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    constraint_values: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let (x, c) = (slice(x, number_variables), slice_mut(constraint_values, number_constraints));
    let ModelCallbacks { constraints, panic, .. } = callbacks;
    panic.evaluate(|| constraints.as_mut().map_or_else(missing_closure, |f| f(x, c, &mut context)))
}

unsafe extern "C" fn jacobian_trampoline(
    number_variables: uno_int,
    _number_constraints: uno_int,
    number_jacobian_nonzeros: uno_int,
    x: *const f64,
    jacobian_values: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let (x, values) = (slice(x, number_variables), slice_mut(jacobian_values, number_jacobian_nonzeros));
    let ModelCallbacks { jacobian, panic, .. } = callbacks;
    panic.evaluate(|| jacobian.as_mut().map_or_else(missing_closure, |f| f(x, values, &mut context)))
}

#[allow(clippy::too_many_arguments)]
unsafe extern "C" fn hessian_trampoline(
    number_variables: uno_int,
    number_constraints: uno_int,
    number_hessian_nonzeros: uno_int,
    x: *const f64,
    objective_multiplier: f64,
    multipliers: *const f64,
    hessian_values: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let x = slice(x, number_variables);
    let y = slice(multipliers, number_constraints);
    let values = slice_mut(hessian_values, number_hessian_nonzeros);
    let ModelCallbacks { hessian, panic, .. } = callbacks;
    panic.evaluate(|| {
        hessian.as_mut().map_or_else(missing_closure, |f| f(x, objective_multiplier, y, values, &mut context))
    })
}

#[allow(clippy::too_many_arguments)]
unsafe extern "C" fn jacobian_operator_trampoline(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    vector: *const f64,
    result: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let x = slice(x, number_variables);
    let (v, result) = (slice(vector, number_variables), slice_mut(result, number_constraints));
    let ModelCallbacks { jacobian_operator, panic, .. } = callbacks;
    panic.evaluate(|| jacobian_operator.as_mut().map_or_else(missing_closure, |f| f(x, v, result, &mut context)))
}

#[allow(clippy::too_many_arguments)]
unsafe extern "C" fn jacobian_transposed_operator_trampoline(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    vector: *const f64,
    result: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let x = slice(x, number_variables);
    let (v, result) = (slice(vector, number_constraints), slice_mut(result, number_variables));
    let ModelCallbacks { jacobian_transposed_operator, panic, .. } = callbacks;
    panic.evaluate(|| {
        jacobian_transposed_operator.as_mut().map_or_else(missing_closure, |f| f(x, v, result, &mut context))
    })
}

#[allow(clippy::too_many_arguments)]
unsafe extern "C" fn hessian_operator_trampoline(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    objective_multiplier: f64,
    multipliers: *const f64,
    vector: *const f64,
    result: *mut f64,
    context: *mut ffi::uno_evaluation_context,
    user_data: *mut c_void,
) -> uno_int {
    let callbacks = model_callbacks(user_data);
    let Some(mut context) = EvaluationContext::from_raw(context) else {
        return missing_context();
    };
    let x = slice(x, number_variables);
    let y = slice(multipliers, number_constraints);
    let (v, result) = (slice(vector, number_variables), slice_mut(result, number_variables));
    let ModelCallbacks { hessian_operator, panic, .. } = callbacks;
    panic.evaluate(|| {
        hessian_operator
            .as_mut()
            .map_or_else(missing_closure, |f| f(x, objective_multiplier, y, v, result, &mut context))
    })
}
