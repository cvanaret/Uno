## Uno's C interface: how to use Uno from C

Uno's C interface allows you to solve an optimization model described by callback functions.
The file `Uno_C_API.cpp` is compiled as part of `libuno` (static or shared) via `make`, and the header `Uno_C_API.h` is installed via `make install`.
The functions of the C API (marked `UNO_API` in the header) are the only symbols exported by the shared library (`libuno.so`, `libuno.dylib`, `uno.dll`): a program that uses Uno has nothing to define, and links against `uno.lib` (MSVC) or `libuno.dll.a` (MinGW) on Windows.

Two examples are available:

- [example_hs015.c](https://github.com/cvanaret/Uno/blob/main/interfaces/C/example/example_hs015.c): the Hock-Schittkowski model hs015, solved with the `filtersqp` preset (requires the third-party QP solver BQPD), and also with HiGHS as LP solver if configured with `-DUNO_EXAMPLE_HIGHS=ON`;
- [example_box_lp.c](https://github.com/cvanaret/Uno/blob/main/interfaces/C/example/example_box_lp.c): a box-constrained LP, solved by Uno's own box LP solver (requires no third-party solver).

Start by including the Uno header:

```c
#include "uno/Uno_C_API.h"
```

### Status codes

The functions of the C API that can fail return a status code of type `uno_int`: `UNO_STATUS_SUCCESS` (0) upon success, and
otherwise a positive code of the single enumeration `uno_status`, whatever the function:

| Code | Meaning |
|------|---------|
| `UNO_STATUS_SUCCESS` | success |
| `UNO_STATUS_INVALID_ARGUMENT` | null handle, null pointer or invalid number of elements |
| `UNO_STATUS_INVALID_INDEX` | the index of a variable, a constraint, an option or a component of the result is not valid, or an entry of the Jacobian or Hessian sparsity pattern lies outside the matrix |
| `UNO_STATUS_INVALID_VALUE` | the value is not valid (optimization sense, sign convention, option value, preset, ...) |
| `UNO_STATUS_NOT_FOUND` | no option has this name |
| `UNO_STATUS_WRONG_TYPE` | the option exists, but has a different type |
| `UNO_STATUS_INVALID_FILE` | the option file cannot be opened or is malformed |
| `UNO_STATUS_NOT_SET` | the option has no value |
| `UNO_STATUS_NOT_AVAILABLE` | there is no result (no optimization yet, or `uno_optimize` failed) |
| `UNO_STATUS_INVALID_MODEL` | the model is incomplete: neither an objective nor constraints, or a missing callback (objective gradient, constraint functions, Jacobian or Hessian); or invalid: a NaN bound, a lower bound greater than the upper bound, a lower bound of +inf, an upper bound of -inf, or a component of the initial primal or dual point that is not finite |
| `UNO_STATUS_INVALID_OPTIONS` | the options cannot be resolved |
| `UNO_STATUS_BUSY` | the solver is in use by an optimization in progress (e.g. called from one of its callbacks) |
| `UNO_STATUS_ERROR` | any other error (e.g. out of memory) |

The header lists, for each function, the codes it can return. `uno_status_message` returns a description of a code:
```c
uno_int status = uno_set_solver_string_option(solver, "logger", "SOLENT");
if (status != UNO_STATUS_SUCCESS) {
   printf("%s\n", uno_status_message(status)); // the value is not valid
}
```

### Building an optimization model

The model and the solver are opaque handles of types `uno_model*` and `uno_solver*` (in C, they convert implicitly
from and to `void*`). The getters take a `const uno_solver*`.

Building an optimization model is incremental and starts with the information about the variables:

```c
uno_model* model = NULL;
uno_int status = uno_create_model(problem_type, number_variables,
   variables_lower_bounds, variables_upper_bounds, base_indexing, &model);
```
or (for an unconstrained model):
```c
uno_int status = uno_create_unconstrained_model(problem_type, number_variables, base_indexing, &model);
```
where `problem_type` is `UNO_PROBLEM_LINEAR`, `UNO_PROBLEM_QUADRATIC` or `UNO_PROBLEM_NONLINEAR`, and `base_indexing` is
`UNO_ZERO_BASED_INDEXING` or `UNO_ONE_BASED_INDEXING`. The creation functions return `UNO_STATUS_SUCCESS`, otherwise
`UNO_STATUS_INVALID_ARGUMENT` (null pointer to the model, non-positive number of variables), `UNO_STATUS_INVALID_VALUE`
(problem type or base indexing) or `UNO_STATUS_ERROR`. The model is written into the last argument, which is set to
`NULL` upon failure.
Bounds (of the variables and of the constraints) whose magnitude is at least `UNO_INFINITY` (1e20) are infinite; a
`NULL` array of bounds means infinite bounds.

The following optional elements can be added or set to the model separately:

- a name for the model (used in Uno's logs and outputs):
```c
uno_set_model_name(model, name)
```

- lower bounds for the variables:
```c
uno_set_variables_lower_bounds(model, variables_lower_bounds)
```

- upper bounds for the variables:
```c
uno_set_variables_upper_bounds(model, variables_upper_bounds)
```

- a lower bound for a given variable:
```c
uno_set_variable_lower_bound(model, variable_index, lower_bound)
```

- an upper bound for a given variable:
```c
uno_set_variable_upper_bound(model, variable_index, upper_bound)
```

- the objective function (and its gradient). It is 0 otherwise;
```c
uno_set_objective(model, optimization_sense, objective_function, objective_gradient);
```

- constraint functions (and their Jacobian);
```c
uno_set_constraints(model, number_constraints, constraint_functions,
   constraints_lower_bounds, constraints_upper_bounds, number_jacobian_nonzeros,
   jacobian_row_indices, jacobian_column_indices, jacobian);
```

- lower bounds for the constraints:
```c
uno_set_constraints_lower_bounds(model, constraints_lower_bounds)
```

- upper bounds for the constraints:
```c
uno_set_constraints_upper_bounds(model, constraints_upper_bounds)
```

- a lower bound for a given constraint:
```c
uno_set_constraint_lower_bound(model, constraint_index, lower_bound)
```

- an upper bound for a given constraint:
```c
uno_set_constraint_upper_bound(model, constraint_index, upper_bound)
```

- the Lagrangian Hessian;
```c
uno_set_lagrangian_hessian(model, number_hessian_nonzeros, hessian_triangular_part, 
   hessian_row_indices, hessian_column_indices, lagrangian_hessian);
```
where `hessian_triangular_part` is `UNO_LOWER_TRIANGLE` or `UNO_UPPER_TRIANGLE`;

- a Jacobian operator (performs Jacobian-vector products);
```c
uno_set_jacobian_operator(model, jacobian_operator);
```

- a Jacobian-transposed operator (performs Jacobian-transposed-vector products);
```c
uno_set_jacobian_transposed_operator(model, jacobian_transposed_operator);
```

- a Hessian operator (performs Hessian-vector products);
```c
uno_set_lagrangian_hessian_operator(model, lagrangian_hessian_operator);
```

- a Lagrangian sign convention (default is `UNO_MULTIPLIER_NEGATIVE`);
```c
uno_set_lagrangian_sign_convention(model, lagrangian_sign_convention);
```

- user data of an arbitrary type (`void*`);
```c
uno_set_user_data(model, user_data);
```

- an initial primal point;
```c
uno_set_initial_primal_iterate(model, initial_primal_iterate);
uno_set_initial_primal_iterate_component(model, index, initial_primal_component); // a single component
```

- an initial dual point.
```c
uno_set_initial_dual_iterate(model, initial_dual_iterate);
uno_set_initial_dual_iterate_component(model, index, initial_dual_component); // a single component
```

*Each of these functions returns `UNO_STATUS_SUCCESS` (0) upon success, and otherwise a positive status code:
`UNO_STATUS_INVALID_ARGUMENT` (null model or array, invalid number of elements), `UNO_STATUS_INVALID_INDEX`,
`UNO_STATUS_INVALID_VALUE` (e.g. invalid optimization sense or sign convention) or `UNO_STATUS_ERROR`.*

Each evaluation callback (objective, constraints, gradient, Jacobian, Hessian and operators) receives the evaluation
context of the evaluated point right before `user_data`. The points that Uno holds at the same time (e.g. the current
iterate and the trial iterate) are evaluated in different contexts, so the callbacks can keep the quantities computed at
a point (e.g. a simulation, or subexpressions shared by several functions) in its context: the evaluation of a trial
iterate does not overwrite those of the current iterate. A workspace (any object) can be attached to a context; it is
`NULL` in a new context.

**The callbacks must check whether `x` is new.** A context is not bound to a point: it may be reused for another point
(e.g. the next trial iterate), and a point copied by Uno (e.g. an accepted trial iterate, or an iterate to which Uno
reverts) may be evaluated in a context that holds the quantities of another point. Store the point with the quantities,
compare `x` with it, and recompute the quantities if `x` is new. The order of the callbacks is not specified either: mark
all the stored quantities invalid when `x` is new, and mark each one valid once it is computed successfully. The other
inputs (the multipliers, the vector of the operators) may change while `x` does not:
```c
uno_int objective(uno_int number_variables, const double* x, double* objective_value, uno_evaluation_context* context,
      void* user_data) {
   void* workspace = NULL;
   uno_evaluation_context_get_workspace(context, &workspace);
   if (workspace == NULL) {
      workspace = create_workspace(number_variables); // user function
      uno_evaluation_context_set_workspace(context, workspace);
   }
   if (is_new_point(workspace, number_variables, x)) { // user function: compares x with the stored point
      store_point(workspace, number_variables, x);     // user function: stores x, marks the quantities invalid
   }
   // reuse the quantities of the workspace computed at x, compute (and mark valid) the others
   ...
}
```
Uno destroys its contexts before `uno_optimize` returns, and passes each workspace (if not `NULL`) to the destructor
of the model, if any, with the user data. Since the optimization works on a copy of the model, the destructor and the
user data are those of the model when `uno_optimize` was called:
```c
void destroy_workspace(void* workspace, void* user_data);
uno_set_evaluation_workspace_destructor(model, destroy_workspace);
```

Each evaluation callback returns:

- 0 if the evaluation succeeded;
- a positive integer if the evaluation failed: Uno handles the error (for example, by backtracking to a closer point);
- a negative integer to stop the optimization immediately: the optimization status is then `UNO_OPTIMIZATION_USER_TERMINATION`, and the
result is the last accepted iterate.

The dimensions of the model are the sizes of the vectors of the iterates and of the result:
```c
uno_int number_variables, number_constraints;
uno_get_model_number_variables(model, &number_variables);
uno_get_model_number_constraints(model, &number_constraints); // 0 if the model has no constraints
```

The memory for the model is allocated by the C interface and must be freed by a call to the function:
```c
uno_destroy_model(model);
```

### Creating an instance of the Uno solver

Create an instance of the Uno solver with a simple function call (it returns `UNO_STATUS_SUCCESS`, or `UNO_STATUS_ERROR`
if the solver could not be allocated):
```c
uno_solver* solver = NULL;
uno_int status = uno_create_solver(&solver);
```

The memory for the solver is allocated by the C interface and must be freed by a call to the function:
```c
uno_destroy_solver(solver);
```

### Passing options to the Uno solver

Options can be passed to the Uno solver:
```c
uno_set_solver_integer_option(solver, "max_iterations", 1000);
uno_set_solver_double_option(solver, "primal_tolerance", 1.0e-6);
uno_set_solver_bool_option(solver, "print_solution", true);
uno_set_solver_string_option(solver, "hessian_model", "exact");
```

Options can also be loaded from a file that contains an `option value` pair per line (the example file `uno_default.opt` in the root directory contains Uno's default options). The options are set in this particular order. A `#` at the start of a token starts a comment; a value that contains whitespace or starts with `#` is double-quoted.
```c
uno_load_solver_option_file(solver, "uno.opt");
```

The option setters and `uno_optimize` never throw. The functions that set options (including `uno_load_solver_option_file` and `uno_set_solver_preset`) return a status code:

- `UNO_STATUS_SUCCESS`: the option was set;
- `UNO_STATUS_INVALID_ARGUMENT`: the solver, the option name, the option value or the file name is null;
- `UNO_STATUS_NOT_FOUND`: no option has this name;
- `UNO_STATUS_WRONG_TYPE`: the option exists, but has a different type;
- `UNO_STATUS_INVALID_VALUE`: the value is not valid for this option. The value of a string option with enumerated values (e.g. `logger`, `hessian_model`, `linear_solver`, `preset`) must be one of its possible values. Whether a solver (e.g. `MA57`) is available in your build is only checked during the optimization (optimization status `UNO_OPTIMIZATION_ALGORITHMIC_ERROR`);
- `UNO_STATUS_INVALID_FILE`: the option file cannot be opened or is malformed;
- `UNO_STATUS_ERROR`: any other error.

If the status is not `UNO_STATUS_SUCCESS`, the options are left unchanged and a warning is printed by the logger.
```c
if (uno_set_solver_string_option(solver, "logger", "SOLENT") != UNO_STATUS_SUCCESS) {
   // handle the error
}
```

Getting the value of an option from the Uno solver:
```c
uno_int max_iterations;
uno_int status = uno_get_solver_integer_option(solver, "max_iterations", &max_iterations);
double primal_tolerance;
status = uno_get_solver_double_option(solver, "primal_tolerance", &primal_tolerance);
bool print_solution;
status = uno_get_solver_bool_option(solver, "print_solution", &print_solution);
const char* hessian_model;
status = uno_get_solver_string_option(solver, "hessian_model", &hessian_model);
```
The getters return `UNO_STATUS_SUCCESS` and write the value if the option has a value. They return `UNO_STATUS_NOT_SET` if the option exists but has no value: some options have no default value and are set by the preset (e.g. `globalization_mechanism`, `hessian_model`). With the `auto` preset, Uno picks them in `uno_optimize` depending on the model, so they have no value before the solve. Likewise, `linear_solver` has no default value: unless it is set, Uno picks the linear solver in `uno_optimize`, once all the options (e.g. `libhsl_path`) are known. Otherwise, they return `UNO_STATUS_INVALID_ARGUMENT`, `UNO_STATUS_NOT_FOUND`, `UNO_STATUS_WRONG_TYPE` or `UNO_STATUS_ERROR`. The value is written only if the status is `UNO_STATUS_SUCCESS`.

The value is the one set by the user, otherwise by the preset, otherwise the default value. After a successful solve, and until the options are modified (or `uno_optimize` is called again), the getters return the values used by the solve: these include the values picked by the `auto` preset (e.g. `globalization_mechanism`) and the string options overridden by the solver (e.g., `hessian_model` may contain `LBFGS` if no Hessian is available).
Note: the user-specified options are persistent between consecutive solves (the possibly overridden options are stored separately).
The string returned by `uno_get_solver_string_option` is owned by the solver: it remains valid until the options of the solver are modified, the next call to `uno_optimize`, or `uno_destroy_solver`.

The strings passed to Uno (option names and values, option file names, preset names, model names) and returned by Uno (option values and names, method description) have at most `UNO_MAX_STRING_LENGTH` (4095) characters, excluding the null terminator. A longer string is rejected (`UNO_STATUS_INVALID_VALUE` for an option value or a preset, `UNO_STATUS_NOT_FOUND` for an option name, `UNO_STATUS_INVALID_FILE` for an option file name, `UNO_STATUS_INVALID_VALUE` for a model name), and Uno reads at most `UNO_MAX_STRING_LENGTH + 1` characters of it.

Setting a preset has Uno mimic an existing solver:
```c
uno_set_solver_preset(solver, "filtersqp");
```

Getting the type of an option (the types do not depend on the solver). The function returns `UNO_STATUS_SUCCESS` and
writes the type (`UNO_OPTION_TYPE_INTEGER`, `UNO_OPTION_TYPE_DOUBLE`, `UNO_OPTION_TYPE_BOOL` or `UNO_OPTION_TYPE_STRING`),
or `UNO_STATUS_NOT_FOUND` if no option has this name:
```c
uno_int option_type;
uno_int status = uno_get_option_type("max_iterations", &option_type);
```

Listing the Uno options:
```c
uno_int uno_get_number_options();
uno_int uno_get_option(index, &option_name, &option_type);
```

The options are accessed by index, between 0 and `uno_get_number_options() - 1` (0-based, whatever the base indexing of the models), and are sorted by name. `uno_get_option` writes the name (owned by Uno, valid until the end of the program) and the type of the option, and returns `UNO_STATUS_SUCCESS`, otherwise `UNO_STATUS_INVALID_ARGUMENT` (null output), `UNO_STATUS_INVALID_INDEX` or `UNO_STATUS_ERROR`. No memory has to be released.

Example of listing the Uno options:
```c
const uno_int number_options = uno_get_number_options();
for (uno_int index = 0; index < number_options; ++index) {
   const char* name;
   uno_int type;
   if (uno_get_option(index, &name, &type) != UNO_STATUS_SUCCESS) {
      continue;
   }
   if (type == UNO_OPTION_TYPE_DOUBLE) {
      double value;
      if (uno_get_solver_double_option(solver, name, &value) == UNO_STATUS_SUCCESS) {
         // user's code ...
      }
   }
   // ...
}
```

## Setting solver callbacks

Setting the user callbacks to the Uno solver (either can be `NULL`; `user_data` is passed to both):
```c
void notify_acceptable_iterate_callback(const uno_iterate* iterate, void* user_data) {
   double primal_feasibility;
   uno_iterate_get_primal_feasibility(iterate, &primal_feasibility);
   // ...
}

uno_int termination_callback(const uno_iterate* iterate, void* user_data) {
   double primal_feasibility, stationarity;
   uno_iterate_get_primal_feasibility(iterate, &primal_feasibility);
   uno_iterate_get_stationarity(iterate, &stationarity);
   return (primal_feasibility < 1e-3 && stationarity < 1e-3) ? 1 : 0; // stop early
}

uno_set_solver_callbacks(solver, notify_acceptable_iterate_callback, termination_callback, user_data);
```
The notify callback is called at each acceptable iterate (also in the feasibility restoration phase, and at the final
iterate). The termination callback is called once per iteration, unless the optimization already stops (convergence,
small step, iteration or time limit), and returns 0 to continue the optimization, or a nonzero value to stop it (the
optimization status is then `UNO_OPTIMIZATION_USER_TERMINATION`).

Both callbacks receive an opaque handle `const uno_iterate*`, valid only during the call. The iterate is in the space of
the model (its numbers of variables and constraints, without the slack or elastic variables that Uno may introduce),
with multipliers in the Lagrangian sign convention of the model, as returned by the result getters. It is queried with
the following functions, which return `UNO_STATUS_SUCCESS` or `UNO_STATUS_INVALID_ARGUMENT`. The size passed to a vector
getter must equal the corresponding dimension of the model, otherwise nothing is written (pass the dimensions to the
callbacks with `user_data` if needed):
```c
uno_iterate_get_primals(iterate, number_variables, primals);
uno_iterate_get_constraint_multipliers(iterate, number_constraints, constraint_multipliers);
uno_iterate_get_lower_bound_multipliers(iterate, number_variables, lower_bound_multipliers);
uno_iterate_get_upper_bound_multipliers(iterate, number_variables, upper_bound_multipliers);
uno_iterate_get_objective_multiplier(iterate, &objective_multiplier);
uno_iterate_get_primal_feasibility(iterate, &primal_feasibility);
uno_iterate_get_stationarity(iterate, &stationarity);
uno_iterate_get_complementarity(iterate, &complementarity);
```

Setting the logger stream callback of the solver: the output of the functions that take this solver as argument (`uno_optimize`, the options and the result functions) goes to this callback. Each solver has its own logger: the output of solvers that have their own logger streams and are used concurrently from different threads does not get mixed up:
```c
uno_set_solver_logger_stream_callback(solver, logger_stream_callback, user_data);
```

and reset it (the output of the solver then goes to the default logger stream):
```c
uno_reset_solver_logger_stream(solver);
```

The logger stream and the callbacks of a solver cannot be replaced during its optimization (e.g. from a callback): the functions fail and return `UNO_STATUS_BUSY`. Likewise, `uno_optimize` returns `UNO_STATUS_BUSY` if the solver is already optimizing.

The logger level (option `logger`) of a solver applies during its optimization only: the previous level is restored afterwards, and the other solvers are not affected.

The logger functions return `UNO_STATUS_SUCCESS` (0) upon success, otherwise `UNO_STATUS_INVALID_ARGUMENT` (null solver or callback), `UNO_STATUS_BUSY` or `UNO_STATUS_ERROR`.

The default logger stream is shared by all the solvers that have no logger stream of their own, and is not synchronized: solvers that run concurrently on different threads must have their own logger streams. Setting the default logger stream callback:
```c
uno_set_logger_stream_callback(logger_stream_callback, user_data);
```

and reset the default logger stream to the standard output:
```c
uno_reset_logger_stream();
```

### Thread safety

Different solvers may optimize different models concurrently on different threads, provided that:

- each solver has its own logger stream (the default logger stream is shared and not synchronized), and the callbacks
  of the models and solvers are thread-safe;
- a solver is used by one optimization at a time, and a model is not modified while another thread starts an
  optimization with it (`uno_optimize` copies the model when the optimization starts);
- the default logger stream (`uno_set_logger_stream_callback`, `uno_reset_logger_stream`) is not modified during the
  optimizations.

The BQPD runs of concurrent optimizations are serialized (BQPD keeps its state in global Fortran common blocks), and
BQPD cannot be used by an optimization started from a callback of BQPD (e.g. a Hessian callback). An optimization
started from another callback (e.g. an objective callback) may use BQPD: the next BQPD run of the outer optimization
does not reuse the state of BQPD. Check the thread
safety of the other third-party solvers (e.g. MUMPS, built with its sequential MPI stub) before using them
concurrently. A Ctrl+C interrupts all the optimizations in progress, except those with the option
`handle_interrupts` set to `false`. The SIGINT handler is process-wide: while an optimization with
`handle_interrupts = true` is in progress, Uno's handler is installed, also for the concurrent optimizations with
`handle_interrupts = false`.

### Solving the model

The model can then be solved by Uno:
```c
uno_int status = uno_optimize(solver, model);
```
`uno_optimize` returns a status code:

- `UNO_STATUS_SUCCESS`: the optimization was carried out and a result is available. Its outcome (success, iteration limit, evaluation error...) is described by the optimization status below;
- `UNO_STATUS_INVALID_ARGUMENT`: the solver or the model is null;
- `UNO_STATUS_INVALID_MODEL`: the model is incomplete (neither an objective nor constraints, or a missing callback) or invalid (a NaN bound, a lower bound greater than the upper bound, a lower bound of +inf, an upper bound of -inf, or a component of the initial point that is not finite);
- `UNO_STATUS_INVALID_OPTIONS`: the options cannot be resolved (e.g. the `auto` preset without any subproblem solver available, or with a `libhsl_path` that cannot be loaded);
- `UNO_STATUS_BUSY`: the solver is already optimizing (e.g. `uno_optimize` called from one of its callbacks);
- `UNO_STATUS_ERROR`: any other error (e.g. out of memory).

In all cases, the result of a previous optimization is discarded. The optimization works on a copy of the model taken when it starts: the model may be modified or destroyed during the optimization (e.g. from a callback), which only affects the next optimizations. A solver destroyed during its own optimization (e.g. `uno_destroy_solver` called from a callback) is destroyed when `uno_optimize` returns. An error raised during the optimization itself, including the construction of the subproblem solvers (e.g. a linear solver that is not available in your build), is reported by the optimization status `UNO_OPTIMIZATION_ALGORITHMIC_ERROR`.

### Inspecting the result

A set of functions allows you to inspect the result of the optimization. They write the value into their last argument and return a status code:

- `UNO_STATUS_SUCCESS`: the value was written;
- `UNO_STATUS_INVALID_ARGUMENT`: the solver or the pointer to the value is null;
- `UNO_STATUS_NOT_AVAILABLE`: there is no result (no optimization yet, or `uno_optimize` failed). No message is printed in this case;
- `UNO_STATUS_INVALID_INDEX`: the index of a component is not valid (the indices follow the base indexing of the model);
- `UNO_STATUS_ERROR`: any other error.

The value is written only if the status is `UNO_STATUS_SUCCESS`.

- the optimization status (`UNO_OPTIMIZATION_SUCCESS`, `UNO_OPTIMIZATION_ITERATION_LIMIT`, `UNO_OPTIMIZATION_TIME_LIMIT`, `UNO_OPTIMIZATION_EVALUATION_ERROR`, `UNO_OPTIMIZATION_ALGORITHMIC_ERROR`, `UNO_OPTIMIZATION_USER_TERMINATION`, `UNO_OPTIMIZATION_USER_INTERRUPTION`, `UNO_OPTIMIZATION_STAGNATION`). `UNO_OPTIMIZATION_STAGNATION` means that Uno could not make progress (round-off steps or too small trust region) before a solution was certified; the solution status (`UNO_SOLUTION_FEASIBLE_SMALL_STEP` or `UNO_SOLUTION_INFEASIBLE_SMALL_STEP`) then tells whether the final iterate is feasible:
```c
uno_int optimization_status;
uno_int status = uno_get_optimization_status(solver, &optimization_status);
```

- the solution status (`UNO_SOLUTION_NOT_OPTIMAL`, `UNO_SOLUTION_FEASIBLE_KKT_POINT`, `UNO_SOLUTION_FEASIBLE_FJ_POINT`, `UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT`, `UNO_SOLUTION_FEASIBLE_SMALL_STEP`, `UNO_SOLUTION_INFEASIBLE_SMALL_STEP`, `UNO_SOLUTION_DIVERGING_ITERATE`, `UNO_SOLUTION_UNBOUNDED_OBJECTIVE`):
```c
uno_int solution_status;
status = uno_get_solution_status(solver, &solution_status);
```

- the objective value of the solution:
```c
double solution_objective;
status = uno_get_solution_objective(solver, &solution_objective);
```

- the primal solution, or one of its components (the size of an array passed to a vector getter must equal the
  corresponding dimension of the solved model, otherwise `UNO_STATUS_INVALID_ARGUMENT` is returned and nothing is written):
```c
status = uno_get_primal_solution(solver, number_variables, primal_solution); // array of size number_variables
status = uno_get_primal_solution_component(solver, index, &primal_component);
```

- the dual solution associated with the general constraints, or one of its components:
```c
status = uno_get_constraint_dual_solution(solver, number_constraints, constraint_dual_solution); // array of size number_constraints
status = uno_get_constraint_dual_solution_component(solver, index, &constraint_dual_component);
```

- the dual solution associated with the lower bounds, or one of its components:
```c
status = uno_get_lower_bound_dual_solution(solver, number_variables, lower_bound_dual_solution); // array of size number_variables
status = uno_get_lower_bound_dual_solution_component(solver, index, &lower_bound_dual_component);
```

- the dual solution associated with the upper bounds, or one of its components:
```c
status = uno_get_upper_bound_dual_solution(solver, number_variables, upper_bound_dual_solution); // array of size number_variables
status = uno_get_upper_bound_dual_solution_component(solver, index, &upper_bound_dual_component);
```

- the constraint values at the solution:
```c
status = uno_get_solution_constraints(solver, number_constraints, constraint_values); // array of size number_constraints
```

- the primal feasibility, stationarity and complementarity measures at the solution:
```c
double primal_feasibility, stationarity, complementarity;
status = uno_get_solution_primal_feasibility(solver, &primal_feasibility);
status = uno_get_solution_stationarity(solver, &stationarity);
status = uno_get_solution_complementarity(solver, &complementarity);
```

- the statistics of the solve:
```c
uno_int number_iterations, number_evaluations;
double solve_time; // wall-clock time, in seconds
status = uno_get_number_iterations(solver, &number_iterations);
status = uno_get_solve_time(solver, &solve_time);
status = uno_get_number_objective_evaluations(solver, &number_evaluations);
// also: uno_get_number_constraint_evaluations, uno_get_number_objective_gradient_evaluations,
// uno_get_number_jacobian_evaluations, uno_get_number_hessian_evaluations, uno_get_number_subproblems_solved
```

- the description of the method used by Uno (the string is owned by the solver). Like the other getters, it returns `UNO_STATUS_NOT_AVAILABLE` if there is no result:
```c
const char* method_description;
status = uno_get_method_description(solver, &method_description);
```
