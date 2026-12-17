## Uno's Fortran interface: how to use Uno from Fortran

Uno provides a Fortran interface built on top of the Uno C API using the module `iso_c_binding`.

To balance completeness and Fortran usability, the interface is split into two files:

* [`uno_c.f90`](https://github.com/cvanaret/Uno/blob/main/interfaces/Fortran/uno_c.f90)
* [`uno_fortran.f90`](https://github.com/cvanaret/Uno/blob/main/interfaces/Fortran/uno_fortran.f90)

The file `uno_c.f90` defines low-level C bindings for all routines that do not involve C strings, together with all Uno constants, enumerations, and type definitions.
Functions whose signatures contain `char *` arguments or return values are intentionally excluded.

The file `uno_fortran.f90` complements this layer by providing Fortran-friendly wrappers for all string-based C API routines.
These wrappers handle the conversion between Fortran `character` variables and null-terminated C strings, as well as the associated memory management.
Trailing blanks are removed from the strings passed to Uno.
A single trailing `c_null_char` (e.g. `'logger'//c_null_char`) is accepted and dropped.
A string that contains `c_null_char` followed by other characters (which C would silently truncate) is rejected by the wrappers without calling the C API: they return the value that the C function returns for an invalid value of that argument (e.g. `UNO_STATUS_INVALID_VALUE` for an option value, `UNO_STATUS_NOT_FOUND` for an option name, `UNO_STATUS_INVALID_VALUE` for a model name).
A string longer than `UNO_MAX_STRING_LENGTH` (4095) characters is rejected by the C API, with the same status codes.
The strings returned by Uno have at most `UNO_MAX_STRING_LENGTH` characters: the wrappers read at most `UNO_MAX_STRING_LENGTH + 1` characters of them.

Used together, `uno_c.f90` and `uno_fortran.f90` provide complete access to the Uno C API.

The functions that can fail return an `integer(uno_int)` status code: `UNO_STATUS_SUCCESS` (0) upon success, and otherwise one of the
codes `UNO_STATUS_*` (the same codes for all the functions; see the C interface). `uno_status_message(status)` returns a
description of a code as a Fortran string.
Both files must be included when using Uno from Fortran and linked against the Uno library (`libuno`).

An example program is available in [`example_uno.f90`](https://github.com/cvanaret/Uno/blob/main/interfaces/Fortran/example_uno.f90).
The handling of `c_null_char` in the strings passed to Uno is tested in [`test_strings.f90`](https://github.com/cvanaret/Uno/blob/main/interfaces/Fortran/test_strings.f90).

### Basic usage

Start by including the Fortran interface:

```fortran
include 'uno_c.f90'
...
contains
  include 'uno_fortran.f90'
...
```

### Using the interface as a Fortran module (optional)

You can also wrap the interface in a module for cleaner `use` statements:

```fortran
module uno
  include 'uno_c.f90'
contains
  include 'uno_fortran.f90'
end module
```

Then simply use it in your program:

```fortran
program my_program
  use uno
  ...
end program
```

This approach avoids `include` statements scattered in your code and allows standard module scoping.

**Remark**: We provide the Fortran interface as include files rather than a precompiled module to maximize portability.
Fortran `.mod` files are compiler-specific and can cause issues when cross-compiling or using different compilers.
By including the source directly, users avoid these problems and can build the interface consistently across platforms.

### Building an optimization model

Building an optimization model is incremental and starts with the variables:

```fortran
type(c_ptr) :: model
integer(uno_int) :: status
status = uno_create_model(problem_type, number_variables, &
                          variables_lower_bounds, variables_upper_bounds, &
                          base_indexing, model)
```
or (for an unconstrained model):
```fortran
status = uno_create_unconstrained_model(problem_type, number_variables, &
                                        base_indexing, model)
```
where `problem_type` is the integer constant `UNO_PROBLEM_LINEAR`, `UNO_PROBLEM_QUADRATIC` or `UNO_PROBLEM_NONLINEAR`.
The functions return `UNO_STATUS_SUCCESS` and write the model into their last argument (`c_null_ptr` upon failure).
Bounds whose magnitude is at least `UNO_INFINITY` (1e20) are infinite.

The following optional elements can be added or set to the model separately:
* a name for the model (used in Uno's logs and outputs):
```fortran
integer(uno_int) :: status
status = uno_set_model_name(model, name)
```

* lower bounds for the variables:
```fortran
integer(uno_int) :: status
status = uno_set_variables_lower_bounds(model, variables_lower_bounds)
```

* upper bounds for the variables:
```fortran
integer(uno_int) :: status
status = uno_set_variables_upper_bounds(model, variables_upper_bounds)
```

* a lower bound for a given variable:
```fortran
integer(uno_int) :: status
status = uno_set_variable_lower_bound(model, variable_index, lower_bound)
```

* an upper bound for a given variable:
```fortran
integer(uno_int) :: status
status = uno_set_variable_upper_bound(model, variable_index, upper_bound)
```

* the objective function and its gradient:

```fortran
integer(uno_int) :: status
status = uno_set_objective(model, optimization_sense, &
                            objective_function, objective_gradient)
```

* constraint functions and their Jacobian:

```fortran
integer(uno_int) :: status
status = uno_set_constraints(model, number_constraints, constraint_functions, &
                              constraints_lower_bounds, constraints_upper_bounds, &
                              number_jacobian_nonzeros, jacobian_row_indices, &
                              jacobian_column_indices, jacobian)
```

* lower bounds for the constraints:
```fortran
integer(uno_int) :: status
status = uno_set_constraints_lower_bounds(model, constraints_lower_bounds)
```

* upper bounds for the constraints:
```fortran
integer(uno_int) :: status
status = uno_set_constraints_upper_bounds(model, constraints_upper_bounds)
```

* a lower bound for a given constraint:
```fortran
integer(uno_int) :: status
status = uno_set_constraint_lower_bound(model, constraint_index, lower_bound)
```

* an upper bound for a given constraint:
```fortran
integer(uno_int) :: status
status = uno_set_constraint_upper_bound(model, constraint_index, upper_bound)
```

* the Lagrangian Hessian:

```fortran
integer(uno_int) :: status
status = uno_set_lagrangian_hessian(model, number_hessian_nonzeros, &
                                     hessian_triangular_part, &
                                     hessian_row_indices, hessian_column_indices, &
                                     lagrangian_hessian)
```
where `hessian_triangular_part` is the integer constant `UNO_LOWER_TRIANGLE` or `UNO_UPPER_TRIANGLE`.

* a Jacobian operator:

```fortran
integer(uno_int) :: status
status = uno_set_jacobian_operator(model, jacobian_operator)
```

* a Jacobian-transposed operator:

```fortran
integer(uno_int) :: status
status = uno_set_jacobian_transposed_operator(model, jacobian_transposed_operator)
```

* a Hessian operator:

```fortran
integer(uno_int) :: status
status = uno_set_lagrangian_hessian_operator(model, lagrangian_hessian_operator)
```

* the Lagrangian sign convention (default is `UNO_MULTIPLIER_NEGATIVE`):

```fortran
integer(uno_int) :: status
status = uno_set_lagrangian_sign_convention(model, lagrangian_sign_convention)
```

* user-defined data:

```fortran
integer(uno_int) :: status
status = uno_set_user_data(model, user_data)
```

* an initial primal point:

```fortran
integer(uno_int) :: status
status = uno_set_initial_primal_iterate(model, initial_primal_iterate)
```

* an initial dual point:

```fortran
integer(uno_int) :: status
status = uno_set_initial_dual_iterate(model, initial_dual_iterate)
```

The dimensions of the model are the sizes of the vectors of the iterates and of the result:

```fortran
integer(uno_int) :: status, number_variables, number_constraints
status = uno_get_model_number_variables(model, number_variables)
status = uno_get_model_number_constraints(model, number_constraints)
```

The memory for the model is allocated by Uno and must be freed with:

```fortran
call uno_destroy_model(model)
```

### Evaluation callbacks and evaluation contexts

The evaluation callbacks have the interfaces declared in `uno_c.f90` (e.g. `uno_objective_callback`). Each one receives
the evaluation context of the evaluated point (a `type(c_ptr)` passed by value) right before `user_data`, and returns
0 if the evaluation succeeded, a positive integer if it failed (Uno then tries another point, e.g. by backtracking), or
a negative integer to stop the optimization (`UNO_OPTIMIZATION_USER_TERMINATION`):

```fortran
function objective(number_variables, x, objective_value, context, user_data) result(res) bind(C)
    integer(uno_int), value :: number_variables
    real(c_double), intent(in) :: x(*)
    real(c_double), intent(out) :: objective_value
    type(c_ptr), value :: context
    type(c_ptr), value :: user_data
    integer(uno_int) :: res
    ...
end function objective
```

The points that Uno holds at the same time (e.g. the current iterate and the trial iterate) are evaluated in different
contexts, so the callbacks can keep the quantities computed at a point (e.g. a simulation, or subexpressions shared by
several functions) in its context: the evaluation of a trial iterate does not overwrite those of the current iterate.
A workspace (any `type(c_ptr)`, e.g. the `c_loc` of a derived type) can be attached to a context; it is `c_null_ptr`
in a new context:

```fortran
type(c_ptr) :: workspace
integer(uno_int) :: status
status = uno_evaluation_context_get_workspace(context, workspace)
status = uno_evaluation_context_set_workspace(context, workspace)
```

**The callbacks must check whether `x` is new.** A context is not bound to a point: it may be reused for another point
(e.g. the next trial iterate), and a point copied by Uno (e.g. an accepted trial iterate, or an iterate to which Uno
reverts) may be evaluated in a context that holds the quantities of another point. Store the point with the quantities,
compare `x` with it, and recompute the quantities if `x` is new. The order of the callbacks is not specified either: mark
all the stored quantities invalid when `x` is new, and mark each one valid once it is computed successfully. The other
inputs (the multipliers, the vector of the operators) may change while `x` does not.

Uno destroys its contexts before `uno_optimize` returns, and passes each workspace (if not `c_null_ptr`) to the
workspace destructor of the model, if any, with the user data. Since the optimization works on a copy of the model, the
destructor and the user data are those of the model when `uno_optimize` was called:

```fortran
subroutine destroy_workspace(workspace, user_data) bind(C)
    type(c_ptr), value :: workspace
    type(c_ptr), value :: user_data
    ...
end subroutine destroy_workspace

integer(uno_int) :: status
status = uno_set_evaluation_workspace_destructor(model, c_funloc(destroy_workspace))
```

### Creating an instance of the Uno solver

Create a solver instance with:

```fortran
type(c_ptr) :: solver
integer(uno_int) :: status
status = uno_create_solver(solver)
```

The memory for the solver is allocated by Uno and must be freed with:

```fortran
call uno_destroy_solver(solver)
```

### Passing options to the Uno solver

Options can be passed individually:

```fortran
integer(uno_int) :: status
integer(uno_int) :: max_iterations = 1000
real(c_double) :: primal_tolerance = 1.0d-6
logical(c_bool) :: print_solution = .true.
character(len=*), parameter :: hessian_model = "exact"

status = uno_set_solver_integer_option(solver, "max_iterations", max_iterations)
status = uno_set_solver_double_option(solver, "primal_tolerance", primal_tolerance)
status = uno_set_solver_bool_option(solver, "print_solution", print_solution)
status = uno_set_solver_string_option(solver, "hessian_model", hessian_model)
```

The functions that set options return a status code: `UNO_STATUS_SUCCESS` if the option was set, otherwise `UNO_STATUS_INVALID_ARGUMENT`, `UNO_STATUS_NOT_FOUND` (unknown option), `UNO_STATUS_WRONG_TYPE`, `UNO_STATUS_INVALID_VALUE` (e.g. a misspelled value of a string option), `UNO_STATUS_INVALID_FILE` or `UNO_STATUS_ERROR`. If the status is not `UNO_STATUS_SUCCESS`, the options are left unchanged.

Options can also be loaded from a file that contains an `option value` pair per line (the example file `uno_default.opt` in the root directory contains Uno's default options). The options are set in this particular order. A `#` at the start of a token starts a comment; a value that contains whitespace or starts with `#` is double-quoted.

```fortran
integer(uno_int) :: status
character(len=*), parameter :: option_file = "uno.opt"

status = uno_load_solver_option_file(solver, option_file)
```

Getting option values:

```fortran
integer(uno_int) :: status
integer(uno_int) :: max_iterations
real(c_double) :: primal_tolerance
logical(c_bool) :: print_solution
character(:), allocatable :: hessian_model

status = uno_get_solver_integer_option(solver, "max_iterations", max_iterations)
status = uno_get_solver_double_option(solver, "primal_tolerance", primal_tolerance)
status = uno_get_solver_bool_option(solver, "print_solution", print_solution)
status = uno_get_solver_string_option(solver, "hessian_model", hessian_model)
```

The getters return `UNO_STATUS_SUCCESS` and write the value if the option has a value, and `UNO_STATUS_NOT_SET` if the option exists but has no value, e.g. an option set by the `auto` preset before the solve. After a successful solve, and until the options are modified, the getters return the values used by the solve, including the values picked by the `auto` preset and the options overridden by the solver. Otherwise, they return `UNO_STATUS_INVALID_ARGUMENT`, `UNO_STATUS_NOT_FOUND`, `UNO_STATUS_WRONG_TYPE` or `UNO_STATUS_ERROR`. The value is written only if the status is `UNO_STATUS_SUCCESS`.

Listing the options (the index is 0-based, and the options are sorted by name):

```fortran
integer(uno_int) :: status, number_options, index, option_type
character(:), allocatable :: option_name

number_options = uno_get_number_options()
do index = 0, number_options - 1
    status = uno_get_option(index, option_name, option_type)
    if (status == UNO_STATUS_SUCCESS .and. option_type == UNO_OPTION_TYPE_DOUBLE) then
        ! user's code ...
    end if
end do
```

`uno_get_option` returns `UNO_STATUS_SUCCESS`, otherwise `UNO_STATUS_INVALID_INDEX` or `UNO_STATUS_ERROR`. The name and the type are written only if the status is `UNO_STATUS_SUCCESS`.

Setting a preset:

```fortran
integer(uno_int) :: status
status = uno_set_solver_preset(solver, "filtersqp")
```

### Setting the solver callbacks

The two solver callbacks (either can be `c_null_funptr`) receive an opaque handle to the iterate, valid only during the
call. The notify callback is called at each acceptable iterate; the termination callback is called once per iteration,
and returns 0 to continue the optimization or a nonzero value to stop it (`UNO_OPTIMIZATION_USER_TERMINATION`):

```fortran
subroutine notify_callback(iterate, user_data) bind(C)
   type(c_ptr), value :: iterate, user_data
   integer(uno_int) :: status
   real(c_double) :: primal_feasibility
   status = uno_iterate_get_primal_feasibility(iterate, primal_feasibility)
end subroutine notify_callback

function termination_callback(iterate, user_data) result(res) bind(C)
   type(c_ptr), value :: iterate, user_data
   integer(uno_int) :: res
   res = 0
end function termination_callback

status = uno_set_solver_callbacks(solver, c_funloc(notify_callback), c_funloc(termination_callback), user_data)
```

The iterate is queried with the following functions, which return `UNO_STATUS_SUCCESS` or `UNO_STATUS_INVALID_ARGUMENT`.
The size passed to a vector getter must equal the corresponding dimension of the model, otherwise nothing is written:

```fortran
status = uno_iterate_get_primals(iterate, number_variables, primals)
status = uno_iterate_get_constraint_multipliers(iterate, number_constraints, constraint_multipliers)
status = uno_iterate_get_lower_bound_multipliers(iterate, number_variables, lower_bound_multipliers)
status = uno_iterate_get_upper_bound_multipliers(iterate, number_variables, upper_bound_multipliers)
status = uno_iterate_get_objective_multiplier(iterate, objective_multiplier)
status = uno_iterate_get_primal_feasibility(iterate, primal_feasibility)
status = uno_iterate_get_stationarity(iterate, stationarity)
status = uno_iterate_get_complementarity(iterate, complementarity)
```

### Solving the model

Solve the optimization problem with:

```fortran
integer(uno_int) :: status
status = uno_optimize(solver, model)
```

`uno_optimize` returns `UNO_STATUS_SUCCESS` if the optimization was carried out (its outcome is given by the optimization status below), otherwise `UNO_STATUS_INVALID_ARGUMENT` (the solver or the model is not valid), `UNO_STATUS_INVALID_MODEL` (the model is incomplete: neither an objective nor constraints, or a missing callback; or invalid, e.g. a lower bound greater than the upper bound), `UNO_STATUS_INVALID_OPTIONS` (the options cannot be resolved, e.g. the `auto` preset without any subproblem solver available), `UNO_STATUS_BUSY` (the solver is already optimizing) or `UNO_STATUS_ERROR`. An error raised during the optimization itself (e.g. a linear solver that is not available in your build) is reported by the optimization status `UNO_OPTIMIZATION_ALGORITHMIC_ERROR`.

### Inspecting the result

The following functions allow you to inspect the solution. They write the value into their last argument and return an `integer(uno_int)` status: `UNO_STATUS_SUCCESS` if the value was written, otherwise `UNO_STATUS_INVALID_ARGUMENT`, `UNO_STATUS_NOT_AVAILABLE` (no optimization yet, or `uno_optimize` failed), `UNO_STATUS_INVALID_INDEX` or `UNO_STATUS_ERROR`. The value is written only if the status is `UNO_STATUS_SUCCESS`.

* optimization status:

```fortran
integer(uno_int) :: status, optimization_status
status = uno_get_optimization_status(solver, optimization_status)
```

* solution status:

```fortran
integer(uno_int) :: solution_status
status = uno_get_solution_status(solver, solution_status)
```

* objective value:

```fortran
real(c_double) :: objective
status = uno_get_solution_objective(solver, objective)
```

* primal solution (or one of its components, with `uno_get_primal_solution_component(solver, index, component)`). The size
  passed to a vector getter must equal the corresponding dimension of the solved model, otherwise
  `UNO_STATUS_INVALID_ARGUMENT` is returned and nothing is written:

```fortran
real(c_double), dimension(number_variables) :: primal_solution
status = uno_get_primal_solution(solver, number_variables, primal_solution)
```

* dual solutions:

```fortran
real(c_double), dimension(number_variables) :: lower_bound_dual_solution, upper_bound_dual_solution
real(c_double), dimension(number_constraints) :: constraint_dual_solution

status = uno_get_constraint_dual_solution(solver, number_constraints, constraint_dual_solution)
status = uno_get_lower_bound_dual_solution(solver, number_variables, lower_bound_dual_solution)
status = uno_get_upper_bound_dual_solution(solver, number_variables, upper_bound_dual_solution)
```

* constraint values:

```fortran
real(c_double), dimension(number_constraints) :: constraint_values

status = uno_get_solution_constraints(solver, number_constraints, constraint_values)
```

* optimality measures:

```fortran
real(c_double) :: primal_feasibility, stationarity, complementarity
status = uno_get_solution_primal_feasibility(solver, primal_feasibility)
status = uno_get_solution_stationarity(solver, stationarity)
status = uno_get_solution_complementarity(solver, complementarity)
```

* solver statistics:

```fortran
integer(uno_int) :: number_iterations
real(c_double) :: solve_time ! wall-clock time, in seconds

status = uno_get_number_iterations(solver, number_iterations)
status = uno_get_solve_time(solver, solve_time)
```

* description of the method:

```fortran
character(:), allocatable :: method_description
status = uno_get_method_description(solver, method_description)
```
