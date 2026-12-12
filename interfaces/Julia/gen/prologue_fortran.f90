use, intrinsic :: iso_c_binding

!---------------------------------------------
! uno_int
!---------------------------------------------
!--- UNO_INT_KIND ---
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
!--- UNO_VERSION ---

!---------------------------------------------
! uno_objective_callback
!---------------------------------------------
abstract interface
   function uno_objective_callback(number_variables, x, context, objective_value, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), intent(out) :: objective_value
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_objective_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_callback
!---------------------------------------------
abstract interface
   function uno_constraints_callback(number_variables, number_constraints, x, context, &
                                     constraint_values, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), intent(out) :: constraint_values(*)
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_callback
   end function
end interface

!---------------------------------------------
! uno_objective_gradient_callback
!---------------------------------------------
abstract interface
   function uno_objective_gradient_callback(number_variables, x, context, gradient, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), intent(out) :: gradient(*)
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_objective_gradient_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_jacobian_callback
!---------------------------------------------
abstract interface
   function uno_constraints_jacobian_callback(number_variables, number_constraints, &
                                              number_jacobian_nonzeros, x, context, &
                                              jacobian_values, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      integer(uno_int), value :: number_jacobian_nonzeros
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), intent(out) :: jacobian_values(*)
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_jacobian_callback
   end function
end interface

!---------------------------------------------
! uno_lagrangian_hessian_callback
!---------------------------------------------
abstract interface
   function uno_lagrangian_hessian_callback(number_variables, number_constraints, &
                                            number_hessian_nonzeros, x, context, &
                                            objective_multiplier, multipliers, &
                                            hessian_values, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      integer(uno_int), value :: number_hessian_nonzeros
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), value :: objective_multiplier
      real(c_double), intent(in) :: multipliers(*)
      real(c_double), intent(out) :: hessian_values(*)
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_lagrangian_hessian_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_jacobian_operator_callback
!---------------------------------------------
abstract interface
   function uno_constraints_jacobian_operator_callback(number_variables, &
                                                       number_constraints, x, context, &
                                                       vector, result, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), intent(in) :: vector(*)
      real(c_double), intent(out) :: result(*)
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_jacobian_operator_callback
   end function
end interface

!---------------------------------------------
! uno_constraints_jacobian_transposed_operator_callback
!---------------------------------------------
abstract interface
   function uno_constraints_jacobian_transposed_operator_callback(number_variables, &
                                                                  number_constraints, x, context, &
                                                                  vector, result, user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), intent(in) :: vector(*)
      real(c_double), intent(out) :: result(*)
      type(c_ptr), value :: user_data
      integer(uno_int) :: uno_constraints_jacobian_transposed_operator_callback
   end function
end interface

!---------------------------------------------
! uno_lagrangian_hessian_operator_callback
!---------------------------------------------
abstract interface
   function uno_lagrangian_hessian_operator_callback(number_variables, &
                                                     number_constraints, x, context, &
                                                     objective_multiplier, &
                                                     multipliers, vector, result, &
                                                     user_data) &
      bind(C)
      import :: uno_int, c_double, c_ptr
      integer(uno_int), value :: number_variables
      integer(uno_int), value :: number_constraints
      real(c_double), intent(in) :: x(*)
      type(c_ptr), value :: context
      real(c_double), value :: objective_multiplier
      real(c_double), intent(in) :: multipliers(*)
      real(c_double), intent(in) :: vector(*)
      real(c_double), intent(out) :: result(*)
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
