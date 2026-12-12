# Copyright (c) 2026 Alexis Montoison and Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

const UNO_MINIMIZE = Cint(1)
const UNO_MAXIMIZE = Cint(-1)

const UNO_MULTIPLIER_POSITIVE = Cint(1)
const UNO_MULTIPLIER_NEGATIVE = Cint(-1)

const UNO_PROBLEM_LINEAR = Cint(0)
const UNO_PROBLEM_QUADRATIC = Cint(1)
const UNO_PROBLEM_NONLINEAR = Cint(2)

const UNO_ZERO_BASED_INDEXING = Cint(0)
const UNO_ONE_BASED_INDEXING = Cint(1)

const UNO_LOWER_TRIANGLE = Cint('L')
const UNO_UPPER_TRIANGLE = Cint('U')

const UNO_MAX_STRING_LENGTH = Cint(4095)

const UNO_INFINITY = 1.0e20

const UNO_OPTION_TYPE_INTEGER = Cint(0)
const UNO_OPTION_TYPE_DOUBLE = Cint(1)
const UNO_OPTION_TYPE_BOOL = Cint(2)
const UNO_OPTION_TYPE_STRING = Cint(3)
const UNO_OPTION_TYPE_NOT_FOUND = Cint(-1)

const UNO_STATUS_SUCCESS = Cint(0)
const UNO_STATUS_INVALID_ARGUMENT = Cint(1)
const UNO_STATUS_INVALID_INDEX = Cint(2)
const UNO_STATUS_INVALID_VALUE = Cint(3)
const UNO_STATUS_NOT_FOUND = Cint(4)
const UNO_STATUS_WRONG_TYPE = Cint(5)
const UNO_STATUS_INVALID_FILE = Cint(6)
const UNO_STATUS_NOT_SET = Cint(7)
const UNO_STATUS_NOT_AVAILABLE = Cint(8)
const UNO_STATUS_INVALID_MODEL = Cint(9)
const UNO_STATUS_INVALID_OPTIONS = Cint(10)
const UNO_STATUS_BUSY = Cint(11)
const UNO_STATUS_ERROR = Cint(12)

const UNO_OPTIMIZATION_SUCCESS = Cint(0)
const UNO_OPTIMIZATION_ITERATION_LIMIT = Cint(1)
const UNO_OPTIMIZATION_TIME_LIMIT = Cint(2)
const UNO_OPTIMIZATION_EVALUATION_ERROR = Cint(3)
const UNO_OPTIMIZATION_ALGORITHMIC_ERROR = Cint(4)
const UNO_OPTIMIZATION_USER_TERMINATION = Cint(5)
const UNO_OPTIMIZATION_USER_INTERRUPTION = Cint(6)
const UNO_OPTIMIZATION_STAGNATION = Cint(7)

const UNO_SOLUTION_NOT_OPTIMAL = Cint(0)
const UNO_SOLUTION_FEASIBLE_KKT_POINT = Cint(1)
const UNO_SOLUTION_FEASIBLE_FJ_POINT = Cint(2)
const UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT = Cint(3)
const UNO_SOLUTION_FEASIBLE_SMALL_STEP = Cint(4)
const UNO_SOLUTION_INFEASIBLE_SMALL_STEP = Cint(5)
const UNO_SOLUTION_DIVERGING_ITERATE = Cint(6)
const UNO_SOLUTION_UNBOUNDED_OBJECTIVE = Cint(7)

function uno_get_version(major, minor, patch)
    @ccall libuno.uno_get_version(major::Ptr{Int32}, minor::Ptr{Int32},
                                  patch::Ptr{Int32})::Cvoid
end

function uno_status_message(status)
    @ccall libuno.uno_status_message(status::Int32)::Cstring
end

function uno_create_model(problem_type, number_variables, variables_lower_bounds,
                          variables_upper_bounds, base_indexing, model)
    @ccall libuno.uno_create_model(problem_type::Int32, number_variables::Int32,
                                   variables_lower_bounds::Ptr{Cdouble},
                                   variables_upper_bounds::Ptr{Cdouble},
                                   base_indexing::Int32, model::Ptr{Ptr{Cvoid}})::Int32
end

function uno_create_unconstrained_model(problem_type, number_variables, base_indexing,
                                        model)
    @ccall libuno.uno_create_unconstrained_model(problem_type::Int32,
                                                 number_variables::Int32,
                                                 base_indexing::Int32,
                                                 model::Ptr{Ptr{Cvoid}})::Int32
end

function uno_set_model_name(model, name)
    @ccall libuno.uno_set_model_name(model::Ptr{Cvoid}, name::Cstring)::Int32
end

function uno_set_variables_lower_bounds(model, variables_lower_bounds)
    @ccall libuno.uno_set_variables_lower_bounds(model::Ptr{Cvoid},
                                                 variables_lower_bounds::Ptr{Cdouble})::Int32
end

function uno_set_variables_upper_bounds(model, variables_upper_bounds)
    @ccall libuno.uno_set_variables_upper_bounds(model::Ptr{Cvoid},
                                                 variables_upper_bounds::Ptr{Cdouble})::Int32
end

function uno_set_variable_lower_bound(model, variable_index, lower_bound)
    @ccall libuno.uno_set_variable_lower_bound(model::Ptr{Cvoid}, variable_index::Int32,
                                               lower_bound::Cdouble)::Int32
end

function uno_set_variable_upper_bound(model, variable_index, upper_bound)
    @ccall libuno.uno_set_variable_upper_bound(model::Ptr{Cvoid}, variable_index::Int32,
                                               upper_bound::Cdouble)::Int32
end

function uno_set_objective(model, optimization_sense, objective_function,
                           objective_gradient)
    @ccall libuno.uno_set_objective(model::Ptr{Cvoid}, optimization_sense::Int32,
                                    objective_function::Ptr{Cvoid},
                                    objective_gradient::Ptr{Cvoid})::Int32
end

function uno_set_constraints(model, number_constraints, constraint_functions,
                             constraints_lower_bounds, constraints_upper_bounds,
                             number_jacobian_nonzeros, jacobian_row_indices,
                             jacobian_column_indices, jacobian)
    @ccall libuno.uno_set_constraints(model::Ptr{Cvoid}, number_constraints::Int32,
                                      constraint_functions::Ptr{Cvoid},
                                      constraints_lower_bounds::Ptr{Cdouble},
                                      constraints_upper_bounds::Ptr{Cdouble},
                                      number_jacobian_nonzeros::Int32,
                                      jacobian_row_indices::Ptr{Int32},
                                      jacobian_column_indices::Ptr{Int32},
                                      jacobian::Ptr{Cvoid})::Int32
end

function uno_set_constraints_lower_bounds(model, constraints_lower_bounds)
    @ccall libuno.uno_set_constraints_lower_bounds(model::Ptr{Cvoid},
                                                   constraints_lower_bounds::Ptr{Cdouble})::Int32
end

function uno_set_constraints_upper_bounds(model, constraints_upper_bounds)
    @ccall libuno.uno_set_constraints_upper_bounds(model::Ptr{Cvoid},
                                                   constraints_upper_bounds::Ptr{Cdouble})::Int32
end

function uno_set_constraint_lower_bound(model, constraint_index, lower_bound)
    @ccall libuno.uno_set_constraint_lower_bound(model::Ptr{Cvoid}, constraint_index::Int32,
                                                 lower_bound::Cdouble)::Int32
end

function uno_set_constraint_upper_bound(model, constraint_index, upper_bound)
    @ccall libuno.uno_set_constraint_upper_bound(model::Ptr{Cvoid}, constraint_index::Int32,
                                                 upper_bound::Cdouble)::Int32
end

function uno_set_jacobian_operator(model, jacobian_operator)
    @ccall libuno.uno_set_jacobian_operator(model::Ptr{Cvoid},
                                            jacobian_operator::Ptr{Cvoid})::Int32
end

function uno_set_jacobian_transposed_operator(model, jacobian_transposed_operator)
    @ccall libuno.uno_set_jacobian_transposed_operator(model::Ptr{Cvoid},
                                                       jacobian_transposed_operator::Ptr{Cvoid})::Int32
end

function uno_set_lagrangian_hessian(model, number_hessian_nonzeros, hessian_triangular_part,
                                    hessian_row_indices, hessian_column_indices,
                                    lagrangian_hessian)
    @ccall libuno.uno_set_lagrangian_hessian(model::Ptr{Cvoid},
                                             number_hessian_nonzeros::Int32,
                                             hessian_triangular_part::Int32,
                                             hessian_row_indices::Ptr{Int32},
                                             hessian_column_indices::Ptr{Int32},
                                             lagrangian_hessian::Ptr{Cvoid})::Int32
end

function uno_set_lagrangian_hessian_operator(model, lagrangian_hessian_operator)
    @ccall libuno.uno_set_lagrangian_hessian_operator(model::Ptr{Cvoid},
                                                      lagrangian_hessian_operator::Ptr{Cvoid})::Int32
end

function uno_set_lagrangian_sign_convention(model, lagrangian_sign_convention)
    @ccall libuno.uno_set_lagrangian_sign_convention(model::Ptr{Cvoid},
                                                     lagrangian_sign_convention::Int32)::Int32
end

function uno_set_user_data(model, user_data)
    @ccall libuno.uno_set_user_data(model::Ptr{Cvoid}, user_data::Ptr{Cvoid})::Int32
end

function uno_set_evaluation_workspace_destructor(model, workspace_destructor)
    @ccall libuno.uno_set_evaluation_workspace_destructor(model::Ptr{Cvoid},
                                                          workspace_destructor::Ptr{Cvoid})::Int32
end

function uno_set_initial_primal_iterate_component(model, index, initial_primal_component)
    @ccall libuno.uno_set_initial_primal_iterate_component(model::Ptr{Cvoid}, index::Int32,
                                                           initial_primal_component::Cdouble)::Int32
end

function uno_set_initial_dual_iterate_component(model, index, initial_dual_component)
    @ccall libuno.uno_set_initial_dual_iterate_component(model::Ptr{Cvoid}, index::Int32,
                                                         initial_dual_component::Cdouble)::Int32
end

function uno_set_initial_primal_iterate(model, initial_primal_iterate)
    @ccall libuno.uno_set_initial_primal_iterate(model::Ptr{Cvoid},
                                                 initial_primal_iterate::Ptr{Cdouble})::Int32
end

function uno_set_initial_dual_iterate(model, initial_dual_iterate)
    @ccall libuno.uno_set_initial_dual_iterate(model::Ptr{Cvoid},
                                               initial_dual_iterate::Ptr{Cdouble})::Int32
end

function uno_create_solver(solver)
    @ccall libuno.uno_create_solver(solver::Ptr{Ptr{Cvoid}})::Int32
end

function uno_set_solver_integer_option(solver, option_name, option_value)
    @ccall libuno.uno_set_solver_integer_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                                option_value::Int32)::Int32
end

function uno_set_solver_double_option(solver, option_name, option_value)
    @ccall libuno.uno_set_solver_double_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                               option_value::Cdouble)::Int32
end

function uno_set_solver_bool_option(solver, option_name, option_value)
    @ccall libuno.uno_set_solver_bool_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                             option_value::Bool)::Int32
end

function uno_set_solver_string_option(solver, option_name, option_value)
    @ccall libuno.uno_set_solver_string_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                               option_value::Cstring)::Int32
end

function uno_get_option_type(option_name, option_type)
    @ccall libuno.uno_get_option_type(option_name::Cstring, option_type::Ptr{Int32})::Int32
end

function uno_get_number_options()
    @ccall libuno.uno_get_number_options()::Int32
end

function uno_get_option(index, option_name, option_type)
    @ccall libuno.uno_get_option(index::Int32, option_name::Ptr{Cstring},
                                 option_type::Ptr{Int32})::Int32
end

function uno_load_solver_option_file(solver, file_name)
    @ccall libuno.uno_load_solver_option_file(solver::Ptr{Cvoid}, file_name::Cstring)::Int32
end

function uno_set_solver_preset(solver, preset_name)
    @ccall libuno.uno_set_solver_preset(solver::Ptr{Cvoid}, preset_name::Cstring)::Int32
end

function uno_set_solver_callbacks(solver, notify_acceptable_iterate_callback,
                                  termination_callback, user_data)
    @ccall libuno.uno_set_solver_callbacks(solver::Ptr{Cvoid},
                                           notify_acceptable_iterate_callback::Ptr{Cvoid},
                                           termination_callback::Ptr{Cvoid},
                                           user_data::Ptr{Cvoid})::Int32
end

function uno_iterate_get_number_variables(iterate, number_variables)
    @ccall libuno.uno_iterate_get_number_variables(iterate::Ptr{Cvoid},
                                                   number_variables::Ptr{Int32})::Int32
end

function uno_iterate_get_number_constraints(iterate, number_constraints)
    @ccall libuno.uno_iterate_get_number_constraints(iterate::Ptr{Cvoid},
                                                     number_constraints::Ptr{Int32})::Int32
end

function uno_iterate_get_primals(iterate, primals)
    @ccall libuno.uno_iterate_get_primals(iterate::Ptr{Cvoid}, primals::Ptr{Cdouble})::Int32
end

function uno_iterate_get_constraint_multipliers(iterate, constraint_multipliers)
    @ccall libuno.uno_iterate_get_constraint_multipliers(iterate::Ptr{Cvoid},
                                                         constraint_multipliers::Ptr{Cdouble})::Int32
end

function uno_iterate_get_lower_bound_multipliers(iterate, lower_bound_multipliers)
    @ccall libuno.uno_iterate_get_lower_bound_multipliers(iterate::Ptr{Cvoid},
                                                          lower_bound_multipliers::Ptr{Cdouble})::Int32
end

function uno_iterate_get_upper_bound_multipliers(iterate, upper_bound_multipliers)
    @ccall libuno.uno_iterate_get_upper_bound_multipliers(iterate::Ptr{Cvoid},
                                                          upper_bound_multipliers::Ptr{Cdouble})::Int32
end

function uno_iterate_get_objective_multiplier(iterate, objective_multiplier)
    @ccall libuno.uno_iterate_get_objective_multiplier(iterate::Ptr{Cvoid},
                                                       objective_multiplier::Ptr{Cdouble})::Int32
end

function uno_iterate_get_primal_feasibility(iterate, primal_feasibility)
    @ccall libuno.uno_iterate_get_primal_feasibility(iterate::Ptr{Cvoid},
                                                     primal_feasibility::Ptr{Cdouble})::Int32
end

function uno_iterate_get_stationarity(iterate, stationarity)
    @ccall libuno.uno_iterate_get_stationarity(iterate::Ptr{Cvoid},
                                               stationarity::Ptr{Cdouble})::Int32
end

function uno_iterate_get_complementarity(iterate, complementarity)
    @ccall libuno.uno_iterate_get_complementarity(iterate::Ptr{Cvoid},
                                                  complementarity::Ptr{Cdouble})::Int32
end

function uno_evaluation_context_get_workspace(context, workspace)
    @ccall libuno.uno_evaluation_context_get_workspace(context::Ptr{Cvoid},
                                                       workspace::Ptr{Ptr{Cvoid}})::Int32
end

function uno_evaluation_context_set_workspace(context, workspace)
    @ccall libuno.uno_evaluation_context_set_workspace(context::Ptr{Cvoid},
                                                       workspace::Ptr{Cvoid})::Int32
end

function uno_set_logger_stream_callback(logger_stream_callback, user_data)
    @ccall libuno.uno_set_logger_stream_callback(logger_stream_callback::Ptr{Cvoid},
                                                 user_data::Ptr{Cvoid})::Int32
end

function uno_reset_logger_stream()
    @ccall libuno.uno_reset_logger_stream()::Int32
end

function uno_set_solver_logger_stream_callback(solver, logger_stream_callback, user_data)
    @ccall libuno.uno_set_solver_logger_stream_callback(solver::Ptr{Cvoid},
                                                        logger_stream_callback::Ptr{Cvoid},
                                                        user_data::Ptr{Cvoid})::Int32
end

function uno_reset_solver_logger_stream(solver)
    @ccall libuno.uno_reset_solver_logger_stream(solver::Ptr{Cvoid})::Int32
end

function _uno_optimize(solver, model)
    @ccall libuno.uno_optimize(solver::Ptr{Cvoid}, model::Ptr{Cvoid})::Int32
end

function uno_get_method_description(solver, method_description)
    @ccall libuno.uno_get_method_description(solver::Ptr{Cvoid},
                                             method_description::Ptr{Cstring})::Int32
end

function uno_get_solver_integer_option(solver, option_name, option_value)
    @ccall libuno.uno_get_solver_integer_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                                option_value::Ptr{Int32})::Int32
end

function uno_get_solver_double_option(solver, option_name, option_value)
    @ccall libuno.uno_get_solver_double_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                               option_value::Ptr{Cdouble})::Int32
end

function uno_get_solver_bool_option(solver, option_name, option_value)
    @ccall libuno.uno_get_solver_bool_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                             option_value::Ptr{Bool})::Int32
end

function uno_get_solver_string_option(solver, option_name, option_value)
    @ccall libuno.uno_get_solver_string_option(solver::Ptr{Cvoid}, option_name::Cstring,
                                               option_value::Ptr{Cstring})::Int32
end

function uno_get_optimization_status(solver, optimization_status)
    @ccall libuno.uno_get_optimization_status(solver::Ptr{Cvoid},
                                              optimization_status::Ptr{Int32})::Int32
end

function uno_get_solution_status(solver, solution_status)
    @ccall libuno.uno_get_solution_status(solver::Ptr{Cvoid},
                                          solution_status::Ptr{Int32})::Int32
end

function uno_get_solution_objective(solver, solution_objective)
    @ccall libuno.uno_get_solution_objective(solver::Ptr{Cvoid},
                                             solution_objective::Ptr{Cdouble})::Int32
end

function uno_get_primal_solution_component(solver, index, primal_component)
    @ccall libuno.uno_get_primal_solution_component(solver::Ptr{Cvoid}, index::Int32,
                                                    primal_component::Ptr{Cdouble})::Int32
end

function uno_get_constraint_dual_solution_component(solver, index,
                                                    constraint_dual_component)
    @ccall libuno.uno_get_constraint_dual_solution_component(solver::Ptr{Cvoid},
                                                             index::Int32,
                                                             constraint_dual_component::Ptr{Cdouble})::Int32
end

function uno_get_lower_bound_dual_solution_component(solver, index,
                                                     lower_bound_dual_component)
    @ccall libuno.uno_get_lower_bound_dual_solution_component(solver::Ptr{Cvoid},
                                                              index::Int32,
                                                              lower_bound_dual_component::Ptr{Cdouble})::Int32
end

function uno_get_upper_bound_dual_solution_component(solver, index,
                                                     upper_bound_dual_component)
    @ccall libuno.uno_get_upper_bound_dual_solution_component(solver::Ptr{Cvoid},
                                                              index::Int32,
                                                              upper_bound_dual_component::Ptr{Cdouble})::Int32
end

function uno_get_solution_number_variables(solver, number_variables)
    @ccall libuno.uno_get_solution_number_variables(solver::Ptr{Cvoid},
                                                    number_variables::Ptr{Int32})::Int32
end

function uno_get_solution_number_constraints(solver, number_constraints)
    @ccall libuno.uno_get_solution_number_constraints(solver::Ptr{Cvoid},
                                                      number_constraints::Ptr{Int32})::Int32
end

function uno_get_primal_solution(solver, size, primal_solution)
    @ccall libuno.uno_get_primal_solution(solver::Ptr{Cvoid}, size::Int32,
                                          primal_solution::Ptr{Cdouble})::Int32
end

function uno_get_constraint_dual_solution(solver, size, constraint_dual_solution)
    @ccall libuno.uno_get_constraint_dual_solution(solver::Ptr{Cvoid}, size::Int32,
                                                   constraint_dual_solution::Ptr{Cdouble})::Int32
end

function uno_get_lower_bound_dual_solution(solver, size, lower_bound_dual_solution)
    @ccall libuno.uno_get_lower_bound_dual_solution(solver::Ptr{Cvoid}, size::Int32,
                                                    lower_bound_dual_solution::Ptr{Cdouble})::Int32
end

function uno_get_upper_bound_dual_solution(solver, size, upper_bound_dual_solution)
    @ccall libuno.uno_get_upper_bound_dual_solution(solver::Ptr{Cvoid}, size::Int32,
                                                    upper_bound_dual_solution::Ptr{Cdouble})::Int32
end

function uno_get_solution_constraints(solver, size, constraint_values)
    @ccall libuno.uno_get_solution_constraints(solver::Ptr{Cvoid}, size::Int32,
                                               constraint_values::Ptr{Cdouble})::Int32
end

function uno_get_solution_primal_feasibility(solver, primal_feasibility)
    @ccall libuno.uno_get_solution_primal_feasibility(solver::Ptr{Cvoid},
                                                      primal_feasibility::Ptr{Cdouble})::Int32
end

function uno_get_solution_stationarity(solver, stationarity)
    @ccall libuno.uno_get_solution_stationarity(solver::Ptr{Cvoid},
                                                stationarity::Ptr{Cdouble})::Int32
end

function uno_get_solution_complementarity(solver, complementarity)
    @ccall libuno.uno_get_solution_complementarity(solver::Ptr{Cvoid},
                                                   complementarity::Ptr{Cdouble})::Int32
end

function uno_get_number_iterations(solver, number_iterations)
    @ccall libuno.uno_get_number_iterations(solver::Ptr{Cvoid},
                                            number_iterations::Ptr{Int32})::Int32
end

function uno_get_solve_time(solver, solve_time)
    @ccall libuno.uno_get_solve_time(solver::Ptr{Cvoid}, solve_time::Ptr{Cdouble})::Int32
end

function uno_get_number_objective_evaluations(solver, number_evaluations)
    @ccall libuno.uno_get_number_objective_evaluations(solver::Ptr{Cvoid},
                                                       number_evaluations::Ptr{Int32})::Int32
end

function uno_get_number_constraint_evaluations(solver, number_evaluations)
    @ccall libuno.uno_get_number_constraint_evaluations(solver::Ptr{Cvoid},
                                                        number_evaluations::Ptr{Int32})::Int32
end

function uno_get_number_objective_gradient_evaluations(solver, number_evaluations)
    @ccall libuno.uno_get_number_objective_gradient_evaluations(solver::Ptr{Cvoid},
                                                                number_evaluations::Ptr{Int32})::Int32
end

function uno_get_number_jacobian_evaluations(solver, number_evaluations)
    @ccall libuno.uno_get_number_jacobian_evaluations(solver::Ptr{Cvoid},
                                                      number_evaluations::Ptr{Int32})::Int32
end

function uno_get_number_hessian_evaluations(solver, number_evaluations)
    @ccall libuno.uno_get_number_hessian_evaluations(solver::Ptr{Cvoid},
                                                     number_evaluations::Ptr{Int32})::Int32
end

function uno_get_number_subproblems_solved(solver, number_subproblems)
    @ccall libuno.uno_get_number_subproblems_solved(solver::Ptr{Cvoid},
                                                    number_subproblems::Ptr{Int32})::Int32
end

function uno_destroy_model(model)
    @ccall libuno.uno_destroy_model(model::Ptr{Cvoid})::Cvoid
end

function uno_destroy_solver(solver)
    @ccall libuno.uno_destroy_solver(solver::Ptr{Cvoid})::Cvoid
end
