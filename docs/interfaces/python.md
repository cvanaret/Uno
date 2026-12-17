# unopy

[unopy](https://pypi.org/project/unopy/), Uno's Python interface, allows you to solve an optimization model described by callback functions.
It can be installed via `pip`:
```bash
pip install unopy
```
unopy also provides a [SciPy interface](scipy.md), with the API of `scipy.optimize.minimize`, and a [GEMSEO interface](gemseo.md), to solve GEMSEO optimization problems and MDO scenarios with Uno.
An implementation example of the Hock-Schittkowski model [hs015](https://vanderbei.princeton.edu/ampl/nlmodels/hs/hs015.mod) is available in the file [example_hs015.py](https://github.com/cvanaret/Uno/blob/main/interfaces/Python/examples/example_hs015.py).

unopy ships with:

- [BQPD](https://github.com/leyffer/BQPD_jll.jl/releases), an indefinite quadratic programming solver
- [MUMPS](https://mumps-solver.org/index.php?page=dwnld), a sparse indefinite symmetric linear solver
- [SSIDS](https://github.com/ralna/spral), SPRAL's sparse indefinite symmetric linear solver (compiled without OpenMP)
- [HiGHS](https://highs.dev), a linear programming and convex quadratic programming solver

## Querying the current Uno version

Query the current Uno version with:
```python
unopy.current_uno_version()
```

## Building an optimization model

Building an optimization model is incremental and starts with the information about the variables:

```python
model = unopy.Model(problem_type, number_variables,
   variables_lower_bounds, variables_upper_bounds)
```
or (for an unconstrained model):
```python
model = unopy.Model(problem_type, number_variables)
```
where `problem_type` is `unopy.PROBLEM_LINEAR`, `unopy.PROBLEM_QUADRATIC` or `unopy.PROBLEM_NONLINEAR`.

The following optional elements can be added or set to the model separately:
- a name for the model (used in Uno's logs and outputs):
```python
model.set_name(name)
```
- lower bounds for the variables:
```python
model.set_variables_lower_bounds(variables_lower_bounds)
```
- upper bounds for the variables:
```python
model.set_variables_upper_bounds(variables_upper_bounds)
```
- a lower bound for a given variable:
```python
model.set_variable_lower_bound(variable_index, lower_bound)
```
- an upper bound for a given variable:
```python
model.set_variable_upper_bound(variable_index, upper_bound)
```
- the objective function (and its gradient). It is 0 otherwise;
```python
model.set_objective(optimization_sense, objective_function, objective_gradient)
```
- constraint functions (and their Jacobian);
```python
model.set_constraints(number_constraints, constraint_functions,
   constraints_lower_bounds, constraints_upper_bounds, number_jacobian_nonzeros,
   jacobian_row_indices, jacobian_column_indices, jacobian)
```
- lower bounds for the constraints:
```python
model.set_constraints_lower_bounds(constraints_lower_bounds)
```
- upper bounds for the constraints:
```python
model.set_constraints_upper_bounds(constraints_upper_bounds)
```
- a lower bound for a given constraint:
```python
model.set_constraint_lower_bound(constraint_index, lower_bound)
```
- an upper bound for a given constraint:
```python
model.set_constraint_upper_bound(constraint_index, upper_bound)
```
- the Lagrangian Hessian;
```python
model.set_lagrangian_hessian(number_hessian_nonzeros, hessian_triangular_part, 
   hessian_row_indices, hessian_column_indices, lagrangian_hessian)
```
- a Jacobian operator (performs Jacobian-vector products);
```python
model.set_jacobian_operator(jacobian_operator)
```
- a Jacobian-transposed operator (performs Jacobian-transposed-vector products);
```python
model.set_jacobian_transposed_operator(jacobian_transposed_operator)
```
- a Hessian operator (performs Hessian-vector products);
```python
model.set_lagrangian_hessian_operator(lagrangian_hessian_operator)
```
- a Lagrangian sign convention (default is `unopy.MULTIPLIER_NEGATIVE`);
```python
model.set_lagrangian_sign_convention(lagrangian_sign_convention)
```
- an initial primal point;
```python
model.set_initial_primal_iterate(initial_primal_iterate)
```
- an initial dual point.
```python
model.set_initial_dual_iterate(initial_dual_iterate)
```

*Each of these functions throws an exception upon failure.*

## Evaluation callbacks and evaluation contexts

The model functions are Python callables that write their results into the NumPy arrays they receive (except the
objective, which returns its value). Each one receives the evaluation context of the evaluated point
(`unopy.EvaluationContext`) as its last argument:
```python
def objective(x, context): ...                                     # returns the objective value
def objective_gradient(x, gradient, context): ...
def constraints(x, constraint_values, context): ...
def jacobian(x, jacobian_values, context): ...
def lagrangian_hessian(x, objective_multiplier, multipliers, hessian_values, context): ...
def jacobian_operator(x, vector, result, context): ...
def jacobian_transposed_operator(x, vector, result, context): ...
def lagrangian_hessian_operator(x, objective_multiplier, multipliers, vector, result, context): ...
```

The points that Uno holds at the same time (e.g. the current iterate and the trial iterate) are evaluated in different
contexts: a callback may attach any object to `context.workspace` (`None` in a new context) to keep the quantities
computed at a point (e.g. a simulation, or subexpressions shared by several functions), and the evaluation of a trial
iterate does not overwrite those of the current iterate.

**The callbacks must check whether `x` is new.** A context is not bound to a point: it may be reused for another point
(e.g. the next trial iterate), and a point copied by Uno (e.g. an accepted trial iterate, or an iterate to which Uno
reverts) may be evaluated in a context that holds the quantities of another point. Store the point with the quantities,
compare `x` with it, and recompute the quantities if `x` is new (`x` is owned by Uno: store a copy). The order of the
callbacks is not specified either: mark all the stored quantities invalid when `x` is new, and mark each one valid once
it is computed successfully. The other inputs (the multipliers, the vector of the operators) may change while `x` does
not:
```python
def objective(x, context):
    if context.workspace is None or not np.array_equal(context.workspace["x"], x):
        context.workspace = {"x": x.copy()}
    if "objective" not in context.workspace:
        context.workspace["objective"] = expensive_objective(x)  # user function
    return context.workspace["objective"]
```

Uno destroys its contexts before `optimize` returns. A context kept by a callback remains a valid Python object, but
accessing its workspace afterwards raises a `RuntimeError`.

## Creating an instance of the Uno solver

Create an instance of the Uno solver with a simple function call:
```python
uno_solver = unopy.UnoSolver()
```

## Passing options to the Uno solver

Options can be passed to the Uno solver:
```python
uno_solver.set_option("print_solution", True)
```

`unopy.options()` lists the Uno options as `(name, type)` pairs, sorted by name. The type is the Python type of the values that `set_option` accepts for this option: `int`, `float`, `bool` or `str` (numpy scalars are accepted, and an `int` is accepted for a `float` option, but a `bool` is never accepted for a numerical option):
```python
for option_name, option_type in unopy.options():
    print(option_name, option_type.__name__)

option_types = dict(unopy.options())  # option name -> type
option_types["max_iterations"]        # int
```

`get_option` returns the value of an option, of the type listed by `unopy.options()` (`None` for an option without a value). Before an optimization, it is the value set by the user, then the value of the preset, then the default value. After an optimization, and until an option is set, it is the value used by the optimization: this includes the values picked by the `auto` preset for the model and the options overridden by the solver (e.g. `constraint_relaxation_strategy` for an unconstrained model):
```python
uno_solver.get_option("max_iterations")  # 2000
for option_name, _ in unopy.options():
    print(option_name, uno_solver.get_option(option_name))
```

Uno accepts a callback that is called on accepted iterates:
```python
uno_solver.set_notify_acceptable_iterate_callback(notify_acceptable_iterate_callback)
```

Uno accepts a termination callback that forces solver termination when it returns `True`:
```python
uno_solver.set_termination_callback(termination_callback)
```

The termination callback is checked once per iteration. To stop Uno immediately from any callback (a model function or a
solver callback), raise `unopy.UserTermination` (or a subclass):
```python
def objective(x, context):
    if out_of_budget():
        raise unopy.UserTermination("evaluation budget exhausted")
    return ...
```
`optimize` then returns the last accepted iterate with the status `OptimizationStatus.USER_TERMINATION`, and the
callbacks are not called again.

A model function that cannot be evaluated at a given point should raise `unopy.EvaluationError`; `ArithmeticError`
(e.g. `ZeroDivisionError`, `OverflowError`) and `ValueError` (e.g. a math domain error) are treated alike. Uno then
backtracks (line search) or reduces the trust-region radius, and evaluates the functions at another point. Any other
exception raised in a model function (e.g. a `TypeError` caused by a bug, or a `KeyboardInterrupt`) or in a solver
callback (notify or termination) stops the optimization, and is raised by `optimize`.

By default, a Ctrl+C interrupts the optimization, which returns the current iterate with the status
`OptimizationStatus.USER_INTERRUPTION`; Python's SIGINT handler is restored afterwards. With
`uno_solver.set_option("handle_interrupts", False)`, Uno leaves Python's handler in place: a Ctrl+C then raises
`KeyboardInterrupt` in the next Python callback, which stops the optimization and is raised by `optimize`.

The output of Uno can be redirected to a Python stream:
```python
uno_solver.set_logger_stream(stream)
```

Uno mimics the state-of-the-art solvers filterSQP and IPOPT via presets:
```python
uno_solver.set_preset("filtersqp")
# or
uno_solver.set_preset("ipopt")
```

## Solving the model

The model can then be solved by Uno:
```python
result = uno_solver.optimize(model)
```
`optimize` raises a `ValueError` if the model is incomplete (neither an objective nor constraints, or a missing
callback) or invalid (a NaN bound, a lower bound greater than the upper bound, a lower bound of +inf, an upper bound of
-inf, or a component of the initial primal or dual point that is not finite). The optimization works on a copy of the
model taken when it starts: the model may be modified during the optimization (e.g. from a callback), which only affects
the next optimizations.

## Inspecting the result

To inspect the result of the optimization, read the attributes of the `result` object:

- the optimization status (`SUCCESS`, `ITERATION_LIMIT`, `TIME_LIMIT`, `EVALUATION_ERROR`, `ALGORITHMIC_ERROR`, `USER_TERMINATION`, `USER_INTERRUPTION`, `STAGNATION`): `result.optimization_status`, a `unopy.OptimizationStatus`. `STAGNATION` means that Uno could not make progress before a solution was certified; the solution status then tells whether the final iterate is feasible
- the solution status (`NOT_OPTIMAL`, `FEASIBLE_KKT_POINT`, `FEASIBLE_FJ_POINT`, `INFEASIBLE_STATIONARY_POINT`, `FEASIBLE_SMALL_STEP`, `INFEASIBLE_SMALL_STEP`, `DIVERGING_ITERATE`, `UNBOUNDED_OBJECTIVE`): `result.solution_status`, a `unopy.SolutionStatus`
- the objective value of the solution: `result.solution_objective`
- the primal solution: `result.primal_solution`
- the dual solution associated with the general constraints: `result.constraint_dual_solution`
- the dual solution associated with the lower bounds: `result.lower_bound_dual_solution`
- the dual solution associated with the upper bounds: `result.upper_bound_dual_solution`
- the constraint values at the solution: `result.solution_constraints`
- the primal feasibility residual at the solution: `result.solution_primal_feasibility`
- the stationarity residual at the solution: `result.solution_stationarity`
- the complementarity residual at the solution: `result.solution_complementarity`
- the number of (outer) iterations: `result.number_iterations`
- the solve time (wall-clock time in seconds): `result.solve_time` (`result.cpu_time` is deprecated)
- the number of objective evaluations: `result.number_objective_evaluations`
- the number of constraint evaluations: `result.number_constraint_evaluations`
- the number of objective gradient evaluations: `result.number_objective_gradient_evaluations`
- the number of Jacobian evaluations: `result.number_jacobian_evaluations`
- the number of Hessian evaluations: `result.number_hessian_evaluations`
- the number of subproblems solved: `result.number_subproblems_solved`

The description of the method used by Uno is returned by `uno_solver.get_method_description()`.
