! Copyright (c) 2026 Alexis Montoison and Charlie Vanaret
! Licensed under the MIT license. See LICENSE file in the project directory for details.

!==============================================================
! Fortran interfaces -- uno_c.f90
!==============================================================

use, intrinsic :: iso_c_binding

!---------------------------------------------
! uno_int
!---------------------------------------------
integer, parameter :: uno_int = c_int32_t

!---------------------------------------------
! Optimization sense
!---------------------------------------------
integer(uno_int), parameter :: UNO_MINIMIZE =  1
integer(uno_int), parameter :: UNO_MAXIMIZE = -1

!---------------------------------------------
! Lagrange multiplier sign convention
!---------------------------------------------
integer(uno_int), parameter :: UNO_MULTIPLIER_POSITIVE =  1
integer(uno_int), parameter :: UNO_MULTIPLIER_NEGATIVE = -1

!---------------------------------------------
! Problem type
!---------------------------------------------
integer(uno_int), parameter :: UNO_PROBLEM_LINEAR    = 0
integer(uno_int), parameter :: UNO_PROBLEM_QUADRATIC = 1
integer(uno_int), parameter :: UNO_PROBLEM_NONLINEAR = 2

!---------------------------------------------
! Base indexing style
!---------------------------------------------
integer(uno_int), parameter :: UNO_ZERO_BASED_INDEXING = 0
integer(uno_int), parameter :: UNO_ONE_BASED_INDEXING  = 1

!---------------------------------------------
! Triangular part
!---------------------------------------------
integer(uno_int), parameter :: UNO_LOWER_TRIANGLE = iachar('L')
integer(uno_int), parameter :: UNO_UPPER_TRIANGLE = iachar('U')

!---------------------------------------------
! Maximum number of characters of a string passed to or returned by Uno
!---------------------------------------------
integer(uno_int), parameter :: UNO_MAX_STRING_LENGTH = 4095

!---------------------------------------------
! Bounds whose magnitude is at least UNO_INFINITY are infinite
!---------------------------------------------
real(c_double), parameter :: UNO_INFINITY = 1.0e20_c_double

!---------------------------------------------
! Option type
!---------------------------------------------
integer(uno_int), parameter :: UNO_OPTION_TYPE_INTEGER   =  0
integer(uno_int), parameter :: UNO_OPTION_TYPE_DOUBLE    =  1
integer(uno_int), parameter :: UNO_OPTION_TYPE_BOOL      =  2
integer(uno_int), parameter :: UNO_OPTION_TYPE_STRING    =  3
integer(uno_int), parameter :: UNO_OPTION_TYPE_NOT_FOUND = -1

!---------------------------------------------
! Status codes returned by the functions of the C API
!---------------------------------------------
integer(uno_int), parameter :: UNO_STATUS_SUCCESS          = 0
integer(uno_int), parameter :: UNO_STATUS_INVALID_ARGUMENT = 1
integer(uno_int), parameter :: UNO_STATUS_INVALID_INDEX    = 2
integer(uno_int), parameter :: UNO_STATUS_INVALID_VALUE    = 3
integer(uno_int), parameter :: UNO_STATUS_NOT_FOUND        = 4
integer(uno_int), parameter :: UNO_STATUS_WRONG_TYPE       = 5
integer(uno_int), parameter :: UNO_STATUS_INVALID_FILE     = 6
integer(uno_int), parameter :: UNO_STATUS_NOT_SET          = 7
integer(uno_int), parameter :: UNO_STATUS_NOT_AVAILABLE    = 8
integer(uno_int), parameter :: UNO_STATUS_INVALID_MODEL    = 9
integer(uno_int), parameter :: UNO_STATUS_INVALID_OPTIONS  = 10
integer(uno_int), parameter :: UNO_STATUS_BUSY             = 11
integer(uno_int), parameter :: UNO_STATUS_ERROR            = 12

!---------------------------------------------
! Optimization status
!---------------------------------------------
integer(uno_int), parameter :: UNO_OPTIMIZATION_SUCCESS           = 0
integer(uno_int), parameter :: UNO_OPTIMIZATION_ITERATION_LIMIT   = 1
integer(uno_int), parameter :: UNO_OPTIMIZATION_TIME_LIMIT        = 2
integer(uno_int), parameter :: UNO_OPTIMIZATION_EVALUATION_ERROR  = 3
integer(uno_int), parameter :: UNO_OPTIMIZATION_ALGORITHMIC_ERROR = 4
integer(uno_int), parameter :: UNO_OPTIMIZATION_USER_TERMINATION  = 5
integer(uno_int), parameter :: UNO_OPTIMIZATION_USER_INTERRUPTION = 6
integer(uno_int), parameter :: UNO_OPTIMIZATION_STAGNATION        = 7

!---------------------------------------------
! Solution status
!---------------------------------------------
integer(uno_int), parameter :: UNO_SOLUTION_NOT_OPTIMAL                 = 0
integer(uno_int), parameter :: UNO_SOLUTION_FEASIBLE_KKT_POINT          = 1
integer(uno_int), parameter :: UNO_SOLUTION_FEASIBLE_FJ_POINT           = 2
integer(uno_int), parameter :: UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT = 3
integer(uno_int), parameter :: UNO_SOLUTION_FEASIBLE_SMALL_STEP         = 4
integer(uno_int), parameter :: UNO_SOLUTION_INFEASIBLE_SMALL_STEP       = 5
integer(uno_int), parameter :: UNO_SOLUTION_DIVERGING_ITERATE           = 6
integer(uno_int), parameter :: UNO_SOLUTION_UNBOUNDED_OBJECTIVE         = 7

!---------------------------------------------
! Uno version
!---------------------------------------------
integer(uno_int), parameter :: UNO_VERSION_MAJOR = 2
integer(uno_int), parameter :: UNO_VERSION_MINOR = 9
integer(uno_int), parameter :: UNO_VERSION_PATCH = 3

!---------------------------------------------
! uno_objective_callback
!---------------------------------------------
abstract interface
   function uno_objective_callback(number_variables, x, objective_value, context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      real(c_double), intent(in) :: x(*)
      real(c_double), intent(out) :: objective_value
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_objective_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_callback
!---------------------------------------------
abstract interface
   function uno_constraints_callback(number_variables, number_constraints, x, constraint_values, &
                                     context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      real(c_double), intent(out) :: constraint_values(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_callback
   end function
end interface

!---------------------------------------------
! uno_objective_gradient_callback
!---------------------------------------------
abstract interface
   function uno_objective_gradient_callback(number_variables, x, gradient, context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      real(c_double), intent(in) :: x(*)
      real(c_double), intent(out) :: gradient(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_objective_gradient_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_jacobian_callback
!---------------------------------------------
abstract interface
   function uno_constraints_jacobian_callback(number_variables, number_constraints, &
                                              number_jacobian_nonzeros, x, jacobian_values, &
                                              context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      integer(uno_int), value :: number_jacobian_nonzeros
      real(c_double), intent(in) :: x(*)
      real(c_double), intent(out) :: jacobian_values(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_jacobian_callback
   end function
end interface

!---------------------------------------------
! uno_lagrangian_hessian_callback
!---------------------------------------------
abstract interface
   function uno_lagrangian_hessian_callback(number_variables, number_constraints, &
                                            number_hessian_nonzeros, x, objective_multiplier, &
                                            multipliers, hessian_values, &
                                            context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      integer(uno_int), value :: number_hessian_nonzeros
      real(c_double), intent(in) :: x(*)
      real(c_double), value :: objective_multiplier
      real(c_double), intent(in) :: multipliers(*)
      real(c_double), intent(out) :: hessian_values(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_lagrangian_hessian_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_jacobian_operator_callback
!---------------------------------------------
abstract interface
   function uno_constraints_jacobian_operator_callback(number_variables, &
                                                       number_constraints, x, vector, &
                                                       result, context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      real(c_double), intent(in) :: vector(*)
      real(c_double), intent(out) :: result(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_jacobian_operator_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_jacobian_transposed_operator_callback
!---------------------------------------------
abstract interface
   function uno_constraints_jacobian_transposed_operator_callback(number_variables, &
                                                                  number_constraints, x, vector, &
                                                                  result, context, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      real(c_double), intent(in) :: vector(*)
      real(c_double), intent(out) :: result(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_jacobian_transposed_operator_callback
   end function
end interface

!---------------------------------------------
! uno_lagrangian_hessian_operator_callback
!---------------------------------------------
abstract interface
   function uno_lagrangian_hessian_operator_callback(number_variables, &
                                                     number_constraints, x, objective_multiplier, &
                                                     multipliers, &
                                                     vector, result, context, &
                                                     user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      real(c_double), value :: objective_multiplier
      real(c_double), intent(in) :: multipliers(*)
      real(c_double), intent(in) :: vector(*)
      real(c_double), intent(out) :: result(*)
      type(c_ptr), value :: context
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_lagrangian_hessian_operator_callback
   end function
end interface

!---------------------------------------------
! uno_notify_acceptable_iterate_callback
!---------------------------------------------
abstract interface
   subroutine uno_notify_acceptable_iterate_callback(iterate, user_data) &
      bind(C)
      import :: c_ptr
      type(c_ptr), value :: iterate
      type(c_ptr), value :: user_data
   end subroutine
end interface

!---------------------------------------------
! uno_termination_callback
!---------------------------------------------
abstract interface
   function uno_termination_callback(iterate, user_data) &
      bind(C)
      import :: uno_int, c_ptr
      type(c_ptr), value :: iterate
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_termination_callback
   end function
end interface

!---------------------------------------------
! uno_evaluation_workspace_destructor
!---------------------------------------------
abstract interface
   subroutine uno_evaluation_workspace_destructor(workspace, user_data) &
      bind(C)
      import :: c_ptr
      type(c_ptr), value :: workspace
      type(c_ptr), value :: user_data
   end subroutine
end interface

!---------------------------------------------
! uno_logger_stream_callback
!---------------------------------------------
abstract interface
   function uno_logger_stream_callback(buffer, length, user_data) &
      bind(C)
      import :: c_char, uno_int, c_ptr
      character(c_char), intent(in) :: buffer(*)
      integer(uno_int), value :: length
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_logger_stream_callback
   end function
end interface

!---------------------------------------------
! uno_get_version
!---------------------------------------------
interface
   subroutine uno_get_version(major, minor, patch) &
      bind(C, name="uno_get_version")
      import :: uno_int
      integer(uno_int) :: major
      integer(uno_int) :: minor
      integer(uno_int) :: patch
   end subroutine uno_get_version
end interface

!---------------------------------------------
! uno_create_model
!---------------------------------------------
interface
   function uno_create_model(problem_type, number_variables, variables_lower_bounds, &
                             variables_upper_bounds, base_indexing, model) &
      result(status) &
      bind(C, name="uno_create_model")
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: problem_type
      integer(uno_int), value :: number_variables
      real(c_double) :: variables_lower_bounds(*)
      real(c_double) :: variables_upper_bounds(*)
      integer(uno_int), value :: base_indexing
      type(c_ptr) :: model
      integer(uno_int) :: status
   end function uno_create_model
end interface

!---------------------------------------------
! uno_create_unconstrained_model
!---------------------------------------------
interface
   function uno_create_unconstrained_model(problem_type, number_variables, &
                                           base_indexing, model) &
      result(status) &
      bind(C, name="uno_create_unconstrained_model")
      import :: uno_int, c_ptr
      integer(uno_int), value :: problem_type
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: base_indexing
      type(c_ptr) :: model
      integer(uno_int) :: status
   end function uno_create_unconstrained_model
end interface

!---------------------------------------------
! uno_set_variables_lower_bounds
!---------------------------------------------
interface
   function uno_set_variables_lower_bounds(model, variables_lower_bounds) &
      result(status) &
      bind(C, name="uno_set_variables_lower_bounds")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: model
      real(c_double) :: variables_lower_bounds(*)
      integer(uno_int) :: status
   end function uno_set_variables_lower_bounds
end interface

!---------------------------------------------
! uno_set_variables_upper_bounds
!---------------------------------------------
interface
   function uno_set_variables_upper_bounds(model, variables_upper_bounds) &
      result(status) &
      bind(C, name="uno_set_variables_upper_bounds")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: model
      real(c_double) :: variables_upper_bounds(*)
      integer(uno_int) :: status
   end function uno_set_variables_upper_bounds
end interface

!---------------------------------------------
! uno_set_variable_lower_bound
!---------------------------------------------
interface
   function uno_set_variable_lower_bound(model, variable_index, lower_bound) &
      result(status) &
      bind(C, name="uno_set_variable_lower_bound")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: variable_index
      real(c_double), value :: lower_bound
      integer(uno_int) :: status
   end function uno_set_variable_lower_bound
end interface

!---------------------------------------------
! uno_set_variable_upper_bound
!---------------------------------------------
interface
   function uno_set_variable_upper_bound(model, variable_index, upper_bound) &
      result(status) &
      bind(C, name="uno_set_variable_upper_bound")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: variable_index
      real(c_double), value :: upper_bound
      integer(uno_int) :: status
   end function uno_set_variable_upper_bound
end interface

!---------------------------------------------
! uno_set_objective
!---------------------------------------------
interface
   function uno_set_objective(model, optimization_sense, objective_function, &
                              objective_gradient) &
      result(status) &
      bind(C, name="uno_set_objective")
      import :: c_ptr, uno_int, c_funptr
      type(c_ptr), value :: model
      integer(uno_int), value :: optimization_sense
      type(c_funptr), value :: objective_function
      type(c_funptr), value :: objective_gradient
      integer(uno_int) :: status
   end function uno_set_objective
end interface

!---------------------------------------------
! uno_set_constraints
!---------------------------------------------
interface
   function uno_set_constraints(model, number_constraints, constraint_functions, &
                                constraints_lower_bounds, constraints_upper_bounds, &
                                number_jacobian_nonzeros, jacobian_row_indices, &
                                jacobian_column_indices, jacobian) &
      result(status) &
      bind(C, name="uno_set_constraints")
      import :: c_ptr, uno_int, c_funptr, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: number_constraints
      type(c_funptr), value :: constraint_functions
      real(c_double) :: constraints_lower_bounds(*)
      real(c_double) :: constraints_upper_bounds(*)
      integer(uno_int), value :: number_jacobian_nonzeros
      integer(uno_int) :: jacobian_row_indices(*)
      integer(uno_int) :: jacobian_column_indices(*)
      type(c_funptr), value :: jacobian
      integer(uno_int) :: status
   end function uno_set_constraints
end interface

!---------------------------------------------
! uno_set_constraints_lower_bounds
!---------------------------------------------
interface
   function uno_set_constraints_lower_bounds(model, constraints_lower_bounds) &
      result(status) &
      bind(C, name="uno_set_constraints_lower_bounds")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: model
      real(c_double) :: constraints_lower_bounds(*)
      integer(uno_int) :: status
   end function uno_set_constraints_lower_bounds
end interface

!---------------------------------------------
! uno_set_constraints_upper_bounds
!---------------------------------------------
interface
   function uno_set_constraints_upper_bounds(model, constraints_upper_bounds) &
      result(status) &
      bind(C, name="uno_set_constraints_upper_bounds")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: model
      real(c_double) :: constraints_upper_bounds(*)
      integer(uno_int) :: status
   end function uno_set_constraints_upper_bounds
end interface

!---------------------------------------------
! uno_set_constraint_lower_bound
!---------------------------------------------
interface
   function uno_set_constraint_lower_bound(model, constraint_index, lower_bound) &
      result(status) &
      bind(C, name="uno_set_constraint_lower_bound")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: constraint_index
      real(c_double), value :: lower_bound
      integer(uno_int) :: status
   end function uno_set_constraint_lower_bound
end interface

!---------------------------------------------
! uno_set_constraint_upper_bound
!---------------------------------------------
interface
   function uno_set_constraint_upper_bound(model, constraint_index, upper_bound) &
      result(status) &
      bind(C, name="uno_set_constraint_upper_bound")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: constraint_index
      real(c_double), value :: upper_bound
      integer(uno_int) :: status
   end function uno_set_constraint_upper_bound
end interface

!---------------------------------------------
! uno_set_jacobian_operator
!---------------------------------------------
interface
   function uno_set_jacobian_operator(model, jacobian_operator) &
      result(status) &
      bind(C, name="uno_set_jacobian_operator")
      import :: c_ptr, c_funptr, uno_int
      type(c_ptr), value :: model
      type(c_funptr), value :: jacobian_operator
      integer(uno_int) :: status
   end function uno_set_jacobian_operator
end interface

!---------------------------------------------
! uno_set_jacobian_transposed_operator
!---------------------------------------------
interface
   function uno_set_jacobian_transposed_operator(model, jacobian_transposed_operator) &
      result(status) &
      bind(C, name="uno_set_jacobian_transposed_operator")
      import :: c_ptr, c_funptr, uno_int
      type(c_ptr), value :: model
      type(c_funptr), value :: jacobian_transposed_operator
      integer(uno_int) :: status
   end function uno_set_jacobian_transposed_operator
end interface

!---------------------------------------------
! uno_set_lagrangian_hessian
!---------------------------------------------
interface
   function uno_set_lagrangian_hessian(model, number_hessian_nonzeros, &
                                       hessian_triangular_part, hessian_row_indices, &
                                       hessian_column_indices, lagrangian_hessian) &
      result(status) &
      bind(C, name="uno_set_lagrangian_hessian")
      import :: c_ptr, uno_int, c_funptr
      type(c_ptr), value :: model
      integer(uno_int), value :: number_hessian_nonzeros
      integer(uno_int), value :: hessian_triangular_part
      integer(uno_int) :: hessian_row_indices(*)
      integer(uno_int) :: hessian_column_indices(*)
      type(c_funptr), value :: lagrangian_hessian
      integer(uno_int) :: status
   end function uno_set_lagrangian_hessian
end interface

!---------------------------------------------
! uno_set_lagrangian_hessian_operator
!---------------------------------------------
interface
   function uno_set_lagrangian_hessian_operator(model, lagrangian_hessian_operator) &
      result(status) &
      bind(C, name="uno_set_lagrangian_hessian_operator")
      import :: c_ptr, c_funptr, uno_int
      type(c_ptr), value :: model
      type(c_funptr), value :: lagrangian_hessian_operator
      integer(uno_int) :: status
   end function uno_set_lagrangian_hessian_operator
end interface

!---------------------------------------------
! uno_set_lagrangian_sign_convention
!---------------------------------------------
interface
   function uno_set_lagrangian_sign_convention(model, lagrangian_sign_convention) &
      result(status) &
      bind(C, name="uno_set_lagrangian_sign_convention")
      import :: c_ptr, uno_int
      type(c_ptr), value :: model
      integer(uno_int), value :: lagrangian_sign_convention
      integer(uno_int) :: status
   end function uno_set_lagrangian_sign_convention
end interface

!---------------------------------------------
! uno_set_user_data
!---------------------------------------------
interface
   function uno_set_user_data(model, user_data) &
      result(status) &
      bind(C, name="uno_set_user_data")
      import :: c_ptr, uno_int
      type(c_ptr), value :: model
      type(c_ptr), value :: user_data
      integer(uno_int) :: status
   end function uno_set_user_data
end interface

!---------------------------------------------
! uno_set_evaluation_workspace_destructor
!---------------------------------------------
interface
   function uno_set_evaluation_workspace_destructor(model, workspace_destructor) &
      result(status) &
      bind(C, name="uno_set_evaluation_workspace_destructor")
      import :: c_ptr, c_funptr, uno_int
      type(c_ptr), value :: model
      type(c_funptr), value :: workspace_destructor
      integer(uno_int) :: status
   end function uno_set_evaluation_workspace_destructor
end interface

!---------------------------------------------
! uno_set_initial_primal_iterate_component
!---------------------------------------------
interface
   function uno_set_initial_primal_iterate_component(model, index, &
                                                     initial_primal_component) &
      result(status) &
      bind(C, name="uno_set_initial_primal_iterate_component")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: index
      real(c_double), value :: initial_primal_component
      integer(uno_int) :: status
   end function uno_set_initial_primal_iterate_component
end interface

!---------------------------------------------
! uno_set_initial_dual_iterate_component
!---------------------------------------------
interface
   function uno_set_initial_dual_iterate_component(model, index, initial_dual_component) &
      result(status) &
      bind(C, name="uno_set_initial_dual_iterate_component")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: model
      integer(uno_int), value :: index
      real(c_double), value :: initial_dual_component
      integer(uno_int) :: status
   end function uno_set_initial_dual_iterate_component
end interface

!---------------------------------------------
! uno_set_initial_primal_iterate
!---------------------------------------------
interface
   function uno_set_initial_primal_iterate(model, initial_primal_iterate) &
      result(status) &
      bind(C, name="uno_set_initial_primal_iterate")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: model
      real(c_double) :: initial_primal_iterate(*)
      integer(uno_int) :: status
   end function uno_set_initial_primal_iterate
end interface

!---------------------------------------------
! uno_set_initial_dual_iterate
!---------------------------------------------
interface
   function uno_set_initial_dual_iterate(model, initial_dual_iterate) &
      result(status) &
      bind(C, name="uno_set_initial_dual_iterate")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: model
      real(c_double) :: initial_dual_iterate(*)
      integer(uno_int) :: status
   end function uno_set_initial_dual_iterate
end interface

!---------------------------------------------
! uno_create_solver
!---------------------------------------------
interface
   function uno_create_solver(solver) &
      result(status) &
      bind(C, name="uno_create_solver")
      import :: c_ptr, uno_int
      type(c_ptr) :: solver
      integer(uno_int) :: status
   end function uno_create_solver
end interface

!---------------------------------------------
! uno_get_number_options
!---------------------------------------------
interface
   function uno_get_number_options() &
      result(number_options) &
      bind(C, name="uno_get_number_options")
      import :: uno_int
      integer(uno_int) :: number_options
   end function uno_get_number_options
end interface

!---------------------------------------------
! uno_set_solver_callbacks
!---------------------------------------------
interface
   function uno_set_solver_callbacks(solver, notify_acceptable_iterate_callback, &
                                     termination_callback, user_data) &
      result(status) &
      bind(C, name="uno_set_solver_callbacks")
      import :: c_ptr, c_funptr, uno_int
      type(c_ptr), value :: solver
      type(c_funptr), value :: notify_acceptable_iterate_callback
      type(c_funptr), value :: termination_callback
      type(c_ptr), value :: user_data
      integer(uno_int) :: status
   end function uno_set_solver_callbacks
end interface

!---------------------------------------------
! uno_iterate_get_number_variables
!---------------------------------------------
interface
   function uno_iterate_get_number_variables(iterate, number_variables) &
      result(status) &
      bind(C, name="uno_iterate_get_number_variables")
      import :: c_ptr, uno_int
      type(c_ptr), value :: iterate
      integer(uno_int) :: number_variables
      integer(uno_int) :: status
   end function uno_iterate_get_number_variables
end interface

!---------------------------------------------
! uno_iterate_get_number_constraints
!---------------------------------------------
interface
   function uno_iterate_get_number_constraints(iterate, number_constraints) &
      result(status) &
      bind(C, name="uno_iterate_get_number_constraints")
      import :: c_ptr, uno_int
      type(c_ptr), value :: iterate
      integer(uno_int) :: number_constraints
      integer(uno_int) :: status
   end function uno_iterate_get_number_constraints
end interface

!---------------------------------------------
! uno_iterate_get_primals
!---------------------------------------------
interface
   function uno_iterate_get_primals(iterate, primals) &
      result(status) &
      bind(C, name="uno_iterate_get_primals")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: primals(*)
      integer(uno_int) :: status
   end function uno_iterate_get_primals
end interface

!---------------------------------------------
! uno_iterate_get_constraint_multipliers
!---------------------------------------------
interface
   function uno_iterate_get_constraint_multipliers(iterate, constraint_multipliers) &
      result(status) &
      bind(C, name="uno_iterate_get_constraint_multipliers")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: constraint_multipliers(*)
      integer(uno_int) :: status
   end function uno_iterate_get_constraint_multipliers
end interface

!---------------------------------------------
! uno_iterate_get_lower_bound_multipliers
!---------------------------------------------
interface
   function uno_iterate_get_lower_bound_multipliers(iterate, lower_bound_multipliers) &
      result(status) &
      bind(C, name="uno_iterate_get_lower_bound_multipliers")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: lower_bound_multipliers(*)
      integer(uno_int) :: status
   end function uno_iterate_get_lower_bound_multipliers
end interface

!---------------------------------------------
! uno_iterate_get_upper_bound_multipliers
!---------------------------------------------
interface
   function uno_iterate_get_upper_bound_multipliers(iterate, upper_bound_multipliers) &
      result(status) &
      bind(C, name="uno_iterate_get_upper_bound_multipliers")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: upper_bound_multipliers(*)
      integer(uno_int) :: status
   end function uno_iterate_get_upper_bound_multipliers
end interface

!---------------------------------------------
! uno_iterate_get_objective_multiplier
!---------------------------------------------
interface
   function uno_iterate_get_objective_multiplier(iterate, objective_multiplier) &
      result(status) &
      bind(C, name="uno_iterate_get_objective_multiplier")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: objective_multiplier
      integer(uno_int) :: status
   end function uno_iterate_get_objective_multiplier
end interface

!---------------------------------------------
! uno_iterate_get_primal_feasibility
!---------------------------------------------
interface
   function uno_iterate_get_primal_feasibility(iterate, primal_feasibility) &
      result(status) &
      bind(C, name="uno_iterate_get_primal_feasibility")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: primal_feasibility
      integer(uno_int) :: status
   end function uno_iterate_get_primal_feasibility
end interface

!---------------------------------------------
! uno_iterate_get_stationarity
!---------------------------------------------
interface
   function uno_iterate_get_stationarity(iterate, stationarity) &
      result(status) &
      bind(C, name="uno_iterate_get_stationarity")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: stationarity
      integer(uno_int) :: status
   end function uno_iterate_get_stationarity
end interface

!---------------------------------------------
! uno_iterate_get_complementarity
!---------------------------------------------
interface
   function uno_iterate_get_complementarity(iterate, complementarity) &
      result(status) &
      bind(C, name="uno_iterate_get_complementarity")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: iterate
      real(c_double) :: complementarity
      integer(uno_int) :: status
   end function uno_iterate_get_complementarity
end interface

!---------------------------------------------
! uno_evaluation_context_get_workspace
!---------------------------------------------
interface
   function uno_evaluation_context_get_workspace(context, workspace) &
      result(status) &
      bind(C, name="uno_evaluation_context_get_workspace")
      import :: c_ptr, uno_int
      type(c_ptr), value :: context
      type(c_ptr) :: workspace
      integer(uno_int) :: status
   end function uno_evaluation_context_get_workspace
end interface

!---------------------------------------------
! uno_evaluation_context_set_workspace
!---------------------------------------------
interface
   function uno_evaluation_context_set_workspace(context, workspace) &
      result(evaluation_context_set_workspace) &
      bind(C, name="uno_evaluation_context_set_workspace")
      import :: c_ptr, uno_int
      type(c_ptr), value :: context
      type(c_ptr), value :: workspace
      integer(uno_int) :: evaluation_context_set_workspace
   end function uno_evaluation_context_set_workspace
end interface

!---------------------------------------------
! uno_set_logger_stream_callback
!---------------------------------------------
interface
   function uno_set_logger_stream_callback(logger_stream_callback, user_data) &
      result(status) &
      bind(C, name="uno_set_logger_stream_callback")
      import :: c_funptr, c_ptr, uno_int
      type(c_funptr), value :: logger_stream_callback
      type(c_ptr), value :: user_data
      integer(uno_int) :: status
   end function uno_set_logger_stream_callback
end interface

!---------------------------------------------
! uno_reset_logger_stream
!---------------------------------------------
interface
   function uno_reset_logger_stream() &
      result(status) &
      bind(C, name="uno_reset_logger_stream")
      import :: uno_int
      integer(uno_int) :: status
   end function uno_reset_logger_stream
end interface

!---------------------------------------------
! uno_set_solver_logger_stream_callback
!---------------------------------------------
interface
   function uno_set_solver_logger_stream_callback(solver, logger_stream_callback, &
                                                  user_data) &
      result(status) &
      bind(C, name="uno_set_solver_logger_stream_callback")
      import :: c_ptr, c_funptr, uno_int
      type(c_ptr), value :: solver
      type(c_funptr), value :: logger_stream_callback
      type(c_ptr), value :: user_data
      integer(uno_int) :: status
   end function uno_set_solver_logger_stream_callback
end interface

!---------------------------------------------
! uno_reset_solver_logger_stream
!---------------------------------------------
interface
   function uno_reset_solver_logger_stream(solver) &
      result(status) &
      bind(C, name="uno_reset_solver_logger_stream")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: status
   end function uno_reset_solver_logger_stream
end interface

!---------------------------------------------
! uno_optimize
!---------------------------------------------
interface
   function uno_optimize(solver, model) &
      result(optimize) &
      bind(C, name="uno_optimize")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      type(c_ptr), value :: model
      integer(uno_int) :: optimize
   end function uno_optimize
end interface

!---------------------------------------------
! uno_get_optimization_status
!---------------------------------------------
interface
   function uno_get_optimization_status(solver, optimization_status) &
      result(status) &
      bind(C, name="uno_get_optimization_status")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: optimization_status
      integer(uno_int) :: status
   end function uno_get_optimization_status
end interface

!---------------------------------------------
! uno_get_solution_status
!---------------------------------------------
interface
   function uno_get_solution_status(solver, solution_status) &
      result(status) &
      bind(C, name="uno_get_solution_status")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: solution_status
      integer(uno_int) :: status
   end function uno_get_solution_status
end interface

!---------------------------------------------
! uno_get_solution_objective
!---------------------------------------------
interface
   function uno_get_solution_objective(solver, solution_objective) &
      result(status) &
      bind(C, name="uno_get_solution_objective")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: solver
      real(c_double) :: solution_objective
      integer(uno_int) :: status
   end function uno_get_solution_objective
end interface

!---------------------------------------------
! uno_get_primal_solution_component
!---------------------------------------------
interface
   function uno_get_primal_solution_component(solver, index, primal_component) &
      result(status) &
      bind(C, name="uno_get_primal_solution_component")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: index
      real(c_double) :: primal_component
      integer(uno_int) :: status
   end function uno_get_primal_solution_component
end interface

!---------------------------------------------
! uno_get_constraint_dual_solution_component
!---------------------------------------------
interface
   function uno_get_constraint_dual_solution_component(solver, index, &
                                                       constraint_dual_component) &
      result(status) &
      bind(C, name="uno_get_constraint_dual_solution_component")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: index
      real(c_double) :: constraint_dual_component
      integer(uno_int) :: status
   end function uno_get_constraint_dual_solution_component
end interface

!---------------------------------------------
! uno_get_lower_bound_dual_solution_component
!---------------------------------------------
interface
   function uno_get_lower_bound_dual_solution_component(solver, index, &
                                                        lower_bound_dual_component) &
      result(status) &
      bind(C, name="uno_get_lower_bound_dual_solution_component")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: index
      real(c_double) :: lower_bound_dual_component
      integer(uno_int) :: status
   end function uno_get_lower_bound_dual_solution_component
end interface

!---------------------------------------------
! uno_get_upper_bound_dual_solution_component
!---------------------------------------------
interface
   function uno_get_upper_bound_dual_solution_component(solver, index, &
                                                        upper_bound_dual_component) &
      result(status) &
      bind(C, name="uno_get_upper_bound_dual_solution_component")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: index
      real(c_double) :: upper_bound_dual_component
      integer(uno_int) :: status
   end function uno_get_upper_bound_dual_solution_component
end interface

!---------------------------------------------
! uno_get_solution_number_variables
!---------------------------------------------
interface
   function uno_get_solution_number_variables(solver, number_variables) &
      result(status) &
      bind(C, name="uno_get_solution_number_variables")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_variables
      integer(uno_int) :: status
   end function uno_get_solution_number_variables
end interface

!---------------------------------------------
! uno_get_solution_number_constraints
!---------------------------------------------
interface
   function uno_get_solution_number_constraints(solver, number_constraints) &
      result(status) &
      bind(C, name="uno_get_solution_number_constraints")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_constraints
      integer(uno_int) :: status
   end function uno_get_solution_number_constraints
end interface

!---------------------------------------------
! uno_get_primal_solution
!---------------------------------------------
interface
   function uno_get_primal_solution(solver, size, primal_solution) &
      result(status) &
      bind(C, name="uno_get_primal_solution")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: size
      real(c_double) :: primal_solution(*)
      integer(uno_int) :: status
   end function uno_get_primal_solution
end interface

!---------------------------------------------
! uno_get_constraint_dual_solution
!---------------------------------------------
interface
   function uno_get_constraint_dual_solution(solver, size, constraint_dual_solution) &
      result(status) &
      bind(C, name="uno_get_constraint_dual_solution")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: size
      real(c_double) :: constraint_dual_solution(*)
      integer(uno_int) :: status
   end function uno_get_constraint_dual_solution
end interface

!---------------------------------------------
! uno_get_lower_bound_dual_solution
!---------------------------------------------
interface
   function uno_get_lower_bound_dual_solution(solver, size, lower_bound_dual_solution) &
      result(status) &
      bind(C, name="uno_get_lower_bound_dual_solution")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: size
      real(c_double) :: lower_bound_dual_solution(*)
      integer(uno_int) :: status
   end function uno_get_lower_bound_dual_solution
end interface

!---------------------------------------------
! uno_get_upper_bound_dual_solution
!---------------------------------------------
interface
   function uno_get_upper_bound_dual_solution(solver, size, upper_bound_dual_solution) &
      result(status) &
      bind(C, name="uno_get_upper_bound_dual_solution")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: size
      real(c_double) :: upper_bound_dual_solution(*)
      integer(uno_int) :: status
   end function uno_get_upper_bound_dual_solution
end interface

!---------------------------------------------
! uno_get_solution_constraints
!---------------------------------------------
interface
   function uno_get_solution_constraints(solver, size, constraint_values) &
      result(status) &
      bind(C, name="uno_get_solution_constraints")
      import :: c_ptr, uno_int, c_double
      type(c_ptr), value :: solver
      integer(uno_int), value :: size
      real(c_double) :: constraint_values(*)
      integer(uno_int) :: status
   end function uno_get_solution_constraints
end interface

!---------------------------------------------
! uno_get_solution_primal_feasibility
!---------------------------------------------
interface
   function uno_get_solution_primal_feasibility(solver, primal_feasibility) &
      result(status) &
      bind(C, name="uno_get_solution_primal_feasibility")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: solver
      real(c_double) :: primal_feasibility
      integer(uno_int) :: status
   end function uno_get_solution_primal_feasibility
end interface

!---------------------------------------------
! uno_get_solution_stationarity
!---------------------------------------------
interface
   function uno_get_solution_stationarity(solver, stationarity) &
      result(status) &
      bind(C, name="uno_get_solution_stationarity")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: solver
      real(c_double) :: stationarity
      integer(uno_int) :: status
   end function uno_get_solution_stationarity
end interface

!---------------------------------------------
! uno_get_solution_complementarity
!---------------------------------------------
interface
   function uno_get_solution_complementarity(solver, complementarity) &
      result(status) &
      bind(C, name="uno_get_solution_complementarity")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: solver
      real(c_double) :: complementarity
      integer(uno_int) :: status
   end function uno_get_solution_complementarity
end interface

!---------------------------------------------
! uno_get_number_iterations
!---------------------------------------------
interface
   function uno_get_number_iterations(solver, number_iterations) &
      result(status) &
      bind(C, name="uno_get_number_iterations")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_iterations
      integer(uno_int) :: status
   end function uno_get_number_iterations
end interface

!---------------------------------------------
! uno_get_solve_time
!---------------------------------------------
interface
   function uno_get_solve_time(solver, solve_time) &
      result(status) &
      bind(C, name="uno_get_solve_time")
      import :: c_ptr, c_double, uno_int
      type(c_ptr), value :: solver
      real(c_double) :: solve_time
      integer(uno_int) :: status
   end function uno_get_solve_time
end interface

!---------------------------------------------
! uno_get_number_objective_evaluations
!---------------------------------------------
interface
   function uno_get_number_objective_evaluations(solver, number_evaluations) &
      result(status) &
      bind(C, name="uno_get_number_objective_evaluations")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_evaluations
      integer(uno_int) :: status
   end function uno_get_number_objective_evaluations
end interface

!---------------------------------------------
! uno_get_number_constraint_evaluations
!---------------------------------------------
interface
   function uno_get_number_constraint_evaluations(solver, number_evaluations) &
      result(status) &
      bind(C, name="uno_get_number_constraint_evaluations")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_evaluations
      integer(uno_int) :: status
   end function uno_get_number_constraint_evaluations
end interface

!---------------------------------------------
! uno_get_number_objective_gradient_evaluations
!---------------------------------------------
interface
   function uno_get_number_objective_gradient_evaluations(solver, number_evaluations) &
      result(status) &
      bind(C, name="uno_get_number_objective_gradient_evaluations")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_evaluations
      integer(uno_int) :: status
   end function uno_get_number_objective_gradient_evaluations
end interface

!---------------------------------------------
! uno_get_number_jacobian_evaluations
!---------------------------------------------
interface
   function uno_get_number_jacobian_evaluations(solver, number_evaluations) &
      result(status) &
      bind(C, name="uno_get_number_jacobian_evaluations")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_evaluations
      integer(uno_int) :: status
   end function uno_get_number_jacobian_evaluations
end interface

!---------------------------------------------
! uno_get_number_hessian_evaluations
!---------------------------------------------
interface
   function uno_get_number_hessian_evaluations(solver, number_evaluations) &
      result(status) &
      bind(C, name="uno_get_number_hessian_evaluations")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_evaluations
      integer(uno_int) :: status
   end function uno_get_number_hessian_evaluations
end interface

!---------------------------------------------
! uno_get_number_subproblems_solved
!---------------------------------------------
interface
   function uno_get_number_subproblems_solved(solver, number_subproblems) &
      result(status) &
      bind(C, name="uno_get_number_subproblems_solved")
      import :: c_ptr, uno_int
      type(c_ptr), value :: solver
      integer(uno_int) :: number_subproblems
      integer(uno_int) :: status
   end function uno_get_number_subproblems_solved
end interface

!---------------------------------------------
! uno_destroy_model
!---------------------------------------------
interface
   subroutine uno_destroy_model(model) &
      bind(C, name="uno_destroy_model")
      import :: c_ptr
      type(c_ptr), value :: model
   end subroutine uno_destroy_model
end interface

!---------------------------------------------
! uno_destroy_solver
!---------------------------------------------
interface
   subroutine uno_destroy_solver(solver) &
      bind(C, name="uno_destroy_solver")
      import :: c_ptr
      type(c_ptr), value :: solver
   end subroutine uno_destroy_solver
end interface
