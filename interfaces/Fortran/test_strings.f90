! Copyright (c) 2026 Alexis Montoison and Charlie Vanaret
! Licensed under the MIT license. See LICENSE file in the project directory for details.

! Tests of the conversion of Fortran strings to C strings in the wrappers of uno_fortran.f90:
! - a single trailing c_null_char (e.g. 'logger'//c_null_char) is accepted and dropped, also when followed by blanks;
! - a string that contains c_null_char followed by other characters is rejected without calling the C API, and the
!   wrapper returns the value that the C function returns for an invalid value of that argument.
! Every rejected string is chosen so that the prefix before its c_null_char is valid: if a wrapper passed it to the C
! API, C would silently truncate it, accept it, and the test would fail.
! No solve is needed: the program only creates models and sets, gets and loads options.
program test_strings
    include 'uno_c.f90'
    character(len=*), parameter :: option_file_name = "test_strings.opt"
    real(c_double), dimension(1) :: lower_bounds = [-huge(1.0d0)], upper_bounds = [huge(1.0d0)]
    type(c_ptr) :: model, solver
    integer(uno_int) :: integer_value
    integer(uno_int) :: number_options, option_index, option_type
    real(c_double) :: double_value
    logical(c_bool) :: bool_value
    character(:), allocatable :: string_value
    character(len=32) :: padded
    integer :: unit, number_failures = 0

    !---------------------------------------------------
    ! Models
    !---------------------------------------------------
    call check_status(uno_create_model(UNO_PROBLEM_NONLINEAR, 1, lower_bounds, upper_bounds, UNO_ONE_BASED_INDEXING, model), &
        UNO_STATUS_SUCCESS, "uno_create_model")
    call check(c_associated(model), "uno_create_model writes the model")
    if (c_associated(model)) then
        call check(uno_set_model_name(model, "hs015"//c_null_char) == UNO_STATUS_SUCCESS, &
            "uno_set_model_name accepts a trailing c_null_char")
        ! a lone c_null_char is the empty name, which falls back to the default name
        call check(uno_set_model_name(model, c_null_char) == UNO_STATUS_SUCCESS, &
            "uno_set_model_name accepts a lone c_null_char")
        ! a c_null_char in the middle is rejected (C would see the valid name "hs015")
        call check(uno_set_model_name(model, "hs015"//c_null_char//"junk") == UNO_STATUS_INVALID_VALUE, &
            "uno_set_model_name rejects a c_null_char in the middle")
        call uno_destroy_model(model)
    end if

    ! the problem type is an integer constant (no string conversion)
    call check_status(uno_create_unconstrained_model(UNO_PROBLEM_LINEAR, 1, UNO_ONE_BASED_INDEXING, model), &
        UNO_STATUS_SUCCESS, "uno_create_unconstrained_model")
    call check(c_associated(model), "uno_create_unconstrained_model writes the model")
    if (c_associated(model)) call uno_destroy_model(model)
    ! the model is set to c_null_ptr upon failure (model still holds the destroyed model here)
    call check_status(uno_create_unconstrained_model(UNO_PROBLEM_NONLINEAR + 1_uno_int, 1, UNO_ONE_BASED_INDEXING, model), &
        UNO_STATUS_INVALID_VALUE, "uno_create_unconstrained_model rejects an invalid problem type")
    call check(.not. c_associated(model), "the model is c_null_ptr upon failure")
    if (c_associated(model)) call uno_destroy_model(model)

    !---------------------------------------------------
    ! Options: a single trailing c_null_char is accepted
    !---------------------------------------------------
    call check_status(uno_create_solver(solver), UNO_STATUS_SUCCESS, "uno_create_solver")
    call check_status(uno_set_solver_preset(solver, "ipopt"//c_null_char), UNO_STATUS_SUCCESS, &
        "uno_set_solver_preset with a trailing c_null_char")

    call check_status(uno_set_solver_integer_option(solver, "max_iterations"//c_null_char, 123), UNO_STATUS_SUCCESS, &
        "uno_set_solver_integer_option with a trailing c_null_char")
    integer_value = -1
    call check_status(uno_get_solver_integer_option(solver, "max_iterations"//c_null_char, integer_value), &
        UNO_STATUS_SUCCESS, "uno_get_solver_integer_option with a trailing c_null_char")
    call check(integer_value == 123, "max_iterations was set to 123")

    call check_status(uno_set_solver_double_option(solver, "primal_tolerance"//c_null_char, 1.0d-7), UNO_STATUS_SUCCESS, &
        "uno_set_solver_double_option with a trailing c_null_char")
    double_value = -1.0d0
    call check_status(uno_get_solver_double_option(solver, "primal_tolerance"//c_null_char, double_value), &
        UNO_STATUS_SUCCESS, "uno_get_solver_double_option with a trailing c_null_char")
    call check(double_value == 1.0d-7, "primal_tolerance was set to 1e-7")

    call check_status(uno_set_solver_bool_option(solver, "print_solution"//c_null_char, logical(.true., c_bool)), &
        UNO_STATUS_SUCCESS, "uno_set_solver_bool_option with a trailing c_null_char")
    bool_value = .false.
    call check_status(uno_get_solver_bool_option(solver, "print_solution"//c_null_char, bool_value), &
        UNO_STATUS_SUCCESS, "uno_get_solver_bool_option with a trailing c_null_char")
    call check(logical(bool_value), "print_solution was set to true")

    call check_status(uno_set_solver_string_option(solver, "logger"//c_null_char, "DEBUG"//c_null_char), &
        UNO_STATUS_SUCCESS, "uno_set_solver_string_option with trailing c_null_char")
    call check_status(uno_get_solver_string_option(solver, "logger"//c_null_char, string_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_string_option with a trailing c_null_char")
    call check_string(string_value, "DEBUG", "logger was set to DEBUG")

    call check_status(uno_get_option_type("max_iterations"//c_null_char, integer_value), UNO_STATUS_SUCCESS, &
        "uno_get_option_type with a trailing c_null_char")
    call check_status(integer_value, UNO_OPTION_TYPE_INTEGER, "uno_get_option_type writes the type")

    ! a fixed-length variable: the trailing c_null_char is followed by blanks
    padded = "logger"//c_null_char
    call check_status(uno_set_solver_string_option(solver, padded, "WARNING"//c_null_char//"   "), UNO_STATUS_SUCCESS, &
        "uno_set_solver_string_option with a trailing c_null_char followed by blanks")
    call check_status(uno_get_solver_string_option(solver, "logger", string_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_string_option")
    call check_string(string_value, "WARNING", "logger was set to WARNING")

    ! option file: max_iterations 77
    open(newunit=unit, file=option_file_name, status="replace", action="write")
    write(unit, "(a)") "max_iterations 77"
    close(unit)
    call check_status(uno_load_solver_option_file(solver, option_file_name//c_null_char), UNO_STATUS_SUCCESS, &
        "uno_load_solver_option_file with a trailing c_null_char")
    call check_status(uno_get_solver_integer_option(solver, "max_iterations", integer_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_integer_option")
    call check(integer_value == 77, "max_iterations was loaded from the option file")

    !---------------------------------------------------
    ! Options: a c_null_char in the middle is rejected, and the options are unchanged
    !---------------------------------------------------
    call check_status(uno_set_solver_integer_option(solver, "max_iterations", 123), UNO_STATUS_SUCCESS, &
        "uno_set_solver_integer_option")
    ! the option file exists: C would load it
    call check_status(uno_load_solver_option_file(solver, option_file_name//c_null_char//"x"), UNO_STATUS_INVALID_FILE, &
        "uno_load_solver_option_file rejects a c_null_char in the middle")
    call check_status(uno_set_solver_preset(solver, "ipopt"//c_null_char//"x"), UNO_STATUS_INVALID_VALUE, &
        "uno_set_solver_preset rejects a c_null_char in the middle")

    call check_status(uno_set_solver_integer_option(solver, "max_iterations"//c_null_char//"x", 5), &
        UNO_STATUS_NOT_FOUND, "uno_set_solver_integer_option rejects a c_null_char in the middle")
    call check_status(uno_set_solver_double_option(solver, "primal_tolerance"//c_null_char//"x", 1.0d-3), &
        UNO_STATUS_NOT_FOUND, "uno_set_solver_double_option rejects a c_null_char in the middle")
    call check_status(uno_set_solver_bool_option(solver, "print_solution"//c_null_char//"x", logical(.false., c_bool)), &
        UNO_STATUS_NOT_FOUND, "uno_set_solver_bool_option rejects a c_null_char in the middle")
    call check_status(uno_set_solver_string_option(solver, "logger"//c_null_char//"x", "INFO"), &
        UNO_STATUS_NOT_FOUND, "uno_set_solver_string_option rejects a c_null_char in the middle of the name")
    call check_status(uno_set_solver_string_option(solver, "logger", "INFO"//c_null_char//"x"), &
        UNO_STATUS_INVALID_VALUE, "uno_set_solver_string_option rejects a c_null_char in the middle of the value")
    ! only a single trailing c_null_char is dropped
    call check_status(uno_set_solver_string_option(solver, "logger", "INFO"//c_null_char//c_null_char), &
        UNO_STATUS_INVALID_VALUE, "uno_set_solver_string_option rejects two trailing c_null_char")
    ! a leading c_null_char
    call check_status(uno_set_solver_string_option(solver, c_null_char//"logger", "INFO"), &
        UNO_STATUS_NOT_FOUND, "uno_set_solver_string_option rejects a leading c_null_char")
    ! a fixed-length variable: the c_null_char is followed by other characters, then by blanks
    padded = "logger"//c_null_char//"x"
    call check_status(uno_set_solver_string_option(solver, padded, "INFO"), &
        UNO_STATUS_NOT_FOUND, "uno_set_solver_string_option rejects a padded name with a c_null_char in the middle")
    call check_status(uno_get_option_type("max_iterations"//c_null_char//"x", integer_value), UNO_STATUS_NOT_FOUND, &
        "uno_get_option_type rejects a c_null_char in the middle")

    ! the getters reject the name and leave the value unchanged
    integer_value = -1
    call check_status(uno_get_solver_integer_option(solver, "max_iterations"//c_null_char//"x", integer_value), &
        UNO_STATUS_NOT_FOUND, "uno_get_solver_integer_option rejects a c_null_char in the middle")
    call check(integer_value == -1, "uno_get_solver_integer_option did not write the value")
    double_value = -1.0d0
    call check_status(uno_get_solver_double_option(solver, "primal_tolerance"//c_null_char//"x", double_value), &
        UNO_STATUS_NOT_FOUND, "uno_get_solver_double_option rejects a c_null_char in the middle")
    call check(double_value == -1.0d0, "uno_get_solver_double_option did not write the value")
    bool_value = .false.
    call check_status(uno_get_solver_bool_option(solver, "print_solution"//c_null_char//"x", bool_value), &
        UNO_STATUS_NOT_FOUND, "uno_get_solver_bool_option rejects a c_null_char in the middle")
    call check(.not. logical(bool_value), "uno_get_solver_bool_option did not write the value")
    string_value = "unchanged"
    call check_status(uno_get_solver_string_option(solver, "logger"//c_null_char//"x", string_value), &
        UNO_STATUS_NOT_FOUND, "uno_get_solver_string_option rejects a c_null_char in the middle")
    call check_string(string_value, "unchanged", "uno_get_solver_string_option did not write the value")

    ! the rejected strings left the options unchanged
    call check_status(uno_get_solver_integer_option(solver, "max_iterations", integer_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_integer_option")
    call check(integer_value == 123, "max_iterations is unchanged")
    call check_status(uno_get_solver_double_option(solver, "primal_tolerance", double_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_double_option")
    call check(double_value == 1.0d-7, "primal_tolerance is unchanged")
    call check_status(uno_get_solver_bool_option(solver, "print_solution", bool_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_bool_option")
    call check(logical(bool_value), "print_solution is unchanged")
    call check_status(uno_get_solver_string_option(solver, "logger", string_value), UNO_STATUS_SUCCESS, &
        "uno_get_solver_string_option")
    call check_string(string_value, "WARNING", "logger is unchanged")

    !---------------------------------------------------
    ! Listing the options: the names are returned without the C null terminator
    !---------------------------------------------------
    number_options = uno_get_number_options()
    call check(number_options > 0, "uno_get_number_options is positive")
    do option_index = 0, number_options - 1
        call check_status(uno_get_option(option_index, string_value, option_type), UNO_STATUS_SUCCESS, &
            "uno_get_option")
        if (index(string_value, c_null_char) > 0) call check(.false., "uno_get_option returns a name without c_null_char")
        call check_status(uno_get_option_type(string_value, integer_value), UNO_STATUS_SUCCESS, &
            "uno_get_option_type of the option " // string_value)
        call check(option_type == integer_value, "uno_get_option returns the type of the option " // string_value)
    end do
    ! an invalid index leaves the outputs unchanged
    string_value = "unchanged"
    option_type = -42
    call check_status(uno_get_option(number_options, string_value, option_type), UNO_STATUS_INVALID_INDEX, &
        "uno_get_option rejects an index past the end")
    call check_status(uno_get_option(-1_uno_int, string_value, option_type), UNO_STATUS_INVALID_INDEX, &
        "uno_get_option rejects a negative index")
    call check_string(string_value, "unchanged", "uno_get_option leaves the name unchanged")
    call check(option_type == -42, "uno_get_option leaves the type unchanged")

    !---------------------------------------------------
    ! Description of a status code
    !---------------------------------------------------
    string_value = uno_status_message(UNO_STATUS_NOT_FOUND)
    call check_string(string_value, "the option does not exist", "uno_status_message(UNO_STATUS_NOT_FOUND)")
    string_value = uno_status_message(-1_uno_int)
    call check_string(string_value, "unknown status", "uno_status_message of an unknown status")

    !---------------------------------------------------
    ! Cleanup
    !---------------------------------------------------
    call uno_destroy_solver(solver)
    open(newunit=unit, file=option_file_name, status="old")
    close(unit, status="delete")
    if (allocated(string_value)) deallocate(string_value)

    if (number_failures > 0) then
        print *, number_failures, ' check(s) failed'
        error stop 1
    end if
    print *, 'All the string tests passed'

contains
    include 'uno_fortran.f90'

    subroutine check(condition, description)
        logical, intent(in) :: condition
        character(len=*), intent(in) :: description
        if (.not. condition) then
            print *, 'FAILED: ', description
            number_failures = number_failures + 1
        end if
    end subroutine check

    subroutine check_status(status, expected_status, description)
        integer(uno_int), intent(in) :: status, expected_status
        character(len=*), intent(in) :: description
        if (status /= expected_status) then
            print *, 'FAILED: ', description, ' returned ', status, ' instead of ', expected_status
            number_failures = number_failures + 1
        end if
    end subroutine check_status

    subroutine check_string(string, expected_string, description)
        character(:), allocatable, intent(in) :: string
        character(len=*), intent(in) :: expected_string
        character(len=*), intent(in) :: description
        if (.not. allocated(string)) then
            print *, 'FAILED: ', description, ' (the string is not allocated)'
            number_failures = number_failures + 1
        else if (string /= expected_string .or. len(string) /= len(expected_string)) then
            print *, 'FAILED: ', description, ' (got "', string, '")'
            number_failures = number_failures + 1
        end if
    end subroutine check_string
end program test_strings
