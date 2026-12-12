#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "uno/Uno_C_API.h"

uno_int objective_function(uno_int /*number_variables*/, const double* x, uno_evaluation_context* /*context*/, double* objective_value, void* /*user_data*/) {
	*objective_value = 100.*pow(x[1] - pow(x[0], 2.), 2.) + pow(1. - x[0], 2.);
	return 0;
}

uno_int objective_function_max(uno_int /*number_variables*/, const double* x, uno_evaluation_context* /*context*/, double* objective_value, void* /*user_data*/) {
	*objective_value = -(100.*pow(x[1] - pow(x[0], 2.), 2.) + pow(1. - x[0], 2.));
	return 0;
}

uno_int constraint_functions(uno_int /*number_variables*/, uno_int /*number_constraints*/, const double* x, uno_evaluation_context* /*context*/,
		double* constraint_values, void* /*user_data*/) {
	constraint_values[0] = x[0]*x[1];
	constraint_values[1] = x[0] + pow(x[1], 2.);
	return 0;
}

uno_int objective_gradient(uno_int /*number_variables*/, const double* x, uno_evaluation_context* /*context*/, double* gradient, void* /*user_data*/) {
	gradient[0] = 400.*pow(x[0], 3.) - 400.*x[0]*x[1] + 2.*x[0] - 2.;
	gradient[1] = 200.*(x[1] - pow(x[0], 2.));
	return 0;
}

uno_int objective_gradient_max(uno_int /*number_variables*/, const double* x, uno_evaluation_context* /*context*/, double* gradient, void* /*user_data*/) {
	gradient[0] = -(400.*pow(x[0], 3.) - 400.*x[0]*x[1] + 2.*x[0] - 2.);
	gradient[1] = -(200.*(x[1] - pow(x[0], 2.)));
	return 0;
}

uno_int constraint_jacobian(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int /*number_jacobian_nonzeros*/,
		const double* x, uno_evaluation_context* /*context*/, double* jacobian_values, void* /*user_data*/) {
	jacobian_values[0] = x[1];
	jacobian_values[1] = 1.;
	jacobian_values[2] = x[0];
	jacobian_values[3] = 2.*x[1];
	return 0.;
}

uno_int lagrangian_hessian_negative_sign(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int /*number_hessian_nonzeros*/,
      const double* x, uno_evaluation_context* /*context*/, double objective_multiplier, const double* multipliers, double* hessian_values, void* /*user_data*/) {
	hessian_values[0] = objective_multiplier*(1200*pow(x[0], 2.) - 400.*x[1] + 2.);
	hessian_values[1] = -400.*objective_multiplier*x[0] - multipliers[0];
	hessian_values[2] = 200.*objective_multiplier - 2.*multipliers[1];
	return 0;
}

uno_int lagrangian_hessian_positive_sign(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int /*number_hessian_nonzeros*/,
      const double* x, uno_evaluation_context* /*context*/, double objective_multiplier, const double* multipliers, double* hessian_values, void* /*user_data*/) {
	hessian_values[0] = objective_multiplier*(1200*pow(x[0], 2.) - 400.*x[1] + 2.);
	hessian_values[1] = -400.*objective_multiplier*x[0] + multipliers[0];
	hessian_values[2] = 200.*objective_multiplier + 2.*multipliers[1];
	return 0;
}

uno_int lagrangian_hessian_max_negative_sign(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int /*number_hessian_nonzeros*/,
		const double* x, uno_evaluation_context* /*context*/, double objective_multiplier, const double* multipliers, double* hessian_values, void* /*user_data*/) {
	hessian_values[0] = -objective_multiplier*(1200*pow(x[0], 2.) - 400.*x[1] + 2.);
	hessian_values[1] = -400.*-objective_multiplier*x[0] - multipliers[0];
	hessian_values[2] = 200.*-objective_multiplier - 2.*multipliers[1];
	return 0;
}

uno_int lagrangian_hessian_max_positive_sign(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int /*number_hessian_nonzeros*/,
		const double* x, uno_evaluation_context* /*context*/, double objective_multiplier, const double* multipliers, double* hessian_values, void* /*user_data*/) {
	hessian_values[0] = -objective_multiplier*(1200*pow(x[0], 2.) - 400.*x[1] + 2.);
	hessian_values[1] = -400.*-objective_multiplier*x[0] + multipliers[0];
	hessian_values[2] = 200.*-objective_multiplier + 2.*multipliers[1];
	return 0;
}

// stops if the result of the optimization could not be retrieved
void check_result(uno_int status, const char* function_name) {
	if (status != UNO_STATUS_SUCCESS) {
		fprintf(stderr, "%s failed with status %d\n", function_name, (int)status);
		exit(EXIT_FAILURE);
	}
}

const char* method_description(const uno_solver* solver) {
	const char* description = NULL;
	check_result(uno_get_method_description(solver, &description), "uno_get_method_description");
	return description;
}

void print_vector(const double* vector, uno_int size) {
	for (size_t index = 0; index < size; ++index) {
		printf("%g ", vector[index]);
	}
	printf("\n");
}

void solve_instance(uno_int optimization_sense, uno_int lagrangian_sign_convention, double reference_objective,
		const double reference_primal_solution[], const double reference_constraint_dual_solution[],
		const double reference_lower_bound_dual_solution[], const double reference_upper_bound_dual_solution[]) {
	// model creation
	const uno_int base_indexing = UNO_ZERO_BASED_INDEXING;
	// variables
	const uno_int number_variables = 2;
	double variables_lower_bounds[] = {-INFINITY, -INFINITY};
	double variables_upper_bounds[] = {0.5, INFINITY};
	// constraints
	const uno_int number_constraints = 2;
	double constraints_lower_bounds[] = {1., 0.};
	double constraints_upper_bounds[] = {INFINITY, INFINITY};
	const uno_int number_jacobian_nonzeros = 4;
	uno_int jacobian_row_indices[] = {0, 1, 0, 1};
	uno_int jacobian_column_indices[] = {0, 0, 1, 1};
	// Hessian
	const uno_int number_hessian_nonzeros = 3;
	const char hessian_triangular_part = UNO_LOWER_TRIANGLE;
	uno_int hessian_row_indices[] = {0, 1, 1};
	uno_int hessian_column_indices[] = {0, 0, 1};
	// initial point
	double x0[] = {-2., 1.};

	uno_model* model = NULL;
	const uno_int model_status = uno_create_model(UNO_PROBLEM_NONLINEAR, number_variables, variables_lower_bounds,
      variables_upper_bounds, base_indexing, &model);
	assert(model_status == UNO_STATUS_SUCCESS);
	if (optimization_sense == UNO_MINIMIZE) {
		uno_set_objective(model, optimization_sense, objective_function, objective_gradient);
	}
	else {
		uno_set_objective(model, optimization_sense, objective_function_max, objective_gradient_max);
	}
	uno_set_constraints(model, number_constraints, constraint_functions, constraints_lower_bounds, constraints_upper_bounds,
		number_jacobian_nonzeros, jacobian_row_indices, jacobian_column_indices, constraint_jacobian);
	uno_set_lagrangian_sign_convention(model, lagrangian_sign_convention);
	if (lagrangian_sign_convention == UNO_MULTIPLIER_NEGATIVE) {
		if (optimization_sense == UNO_MINIMIZE) {
			uno_set_lagrangian_hessian(model, number_hessian_nonzeros, hessian_triangular_part, hessian_row_indices,
				hessian_column_indices, lagrangian_hessian_negative_sign);
		}
		else {
			uno_set_lagrangian_hessian(model, number_hessian_nonzeros, hessian_triangular_part, hessian_row_indices,
				hessian_column_indices, lagrangian_hessian_max_negative_sign);
		}
	}
	else {
		if (optimization_sense == UNO_MINIMIZE) {
			uno_set_lagrangian_hessian(model, number_hessian_nonzeros, hessian_triangular_part, hessian_row_indices,
				hessian_column_indices, lagrangian_hessian_positive_sign);
		}
		else {
			uno_set_lagrangian_hessian(model, number_hessian_nonzeros, hessian_triangular_part, hessian_row_indices,
				hessian_column_indices, lagrangian_hessian_max_positive_sign);
		}
	}
	uno_set_initial_primal_iterate(model, x0);

	// solver creation
	uno_solver* solver = NULL;
	const uno_int solver_status = uno_create_solver(&solver);
	assert(solver_status == UNO_STATUS_SUCCESS);
	const uno_int preset_status = uno_set_solver_preset(solver, "filtersqp");
	assert(preset_status == UNO_STATUS_SUCCESS);
	const uno_int logger_status = uno_set_solver_string_option(solver, "logger", "INFO");
	assert(logger_status == UNO_STATUS_SUCCESS);

	// solve
	const uno_int optimize_status = uno_optimize(solver, model);
	assert(optimize_status == UNO_STATUS_SUCCESS);
	
	// tests
	uno_int optimization_status;
	check_result(uno_get_optimization_status(solver, &optimization_status), "uno_get_optimization_status");
	assert(optimization_status == UNO_OPTIMIZATION_SUCCESS);
	uno_int iterate_status;
	check_result(uno_get_solution_status(solver, &iterate_status), "uno_get_solution_status");
	assert(iterate_status == UNO_SOLUTION_FEASIBLE_KKT_POINT);
	// objective
	double solution_objective;
	check_result(uno_get_solution_objective(solver, &solution_objective), "uno_get_solution_objective");
	assert(solution_objective == reference_objective);
	// primal solution
	double primal_solution[number_variables];
	check_result(uno_get_primal_solution(solver, number_variables, primal_solution), "uno_get_primal_solution");
	for (size_t variable_index = 0; variable_index < number_variables; ++variable_index) {
		assert(primal_solution[variable_index] == reference_primal_solution[variable_index]);
	}
	// constraint dual solution
	double constraint_dual_solution[number_constraints];
	check_result(uno_get_constraint_dual_solution(solver, number_constraints, constraint_dual_solution), "uno_get_constraint_dual_solution");
	for (size_t constraint_index = 0; constraint_index < number_constraints; ++constraint_index) {
		assert(constraint_dual_solution[constraint_index] == reference_constraint_dual_solution[constraint_index]);
	}
	// lower bound dual solution
	double lower_bound_dual_solution[number_variables];
	check_result(uno_get_lower_bound_dual_solution(solver, number_variables, lower_bound_dual_solution), "uno_get_lower_bound_dual_solution");
	for (size_t variable_index = 0; variable_index < number_variables; ++variable_index) {
		assert(lower_bound_dual_solution[variable_index] == reference_lower_bound_dual_solution[variable_index]);
	}
	// upper bound dual solution
	double upper_bound_dual_solution[number_variables];
	check_result(uno_get_upper_bound_dual_solution(solver, number_variables, upper_bound_dual_solution), "uno_get_upper_bound_dual_solution");
	for (size_t variable_index = 0; variable_index < number_variables; ++variable_index) {
		assert(upper_bound_dual_solution[variable_index] == reference_upper_bound_dual_solution[variable_index]);
	}
	
	// cleanup
	uno_destroy_solver(solver);
	uno_destroy_model(model);
}

int main() {
	const double reference_objective = 306.5;
	const double reference_primal_solution[] = {0.5, 2};
	const double reference_constraint_dual_solution_negative[] = {700., 0.};
	const double reference_constraint_dual_solution_positive[] = {-700., 0.};
	const double reference_lower_bound_dual_solution[] = {0., 0.};
	const double reference_upper_bound_dual_solution_negative[] = {-1751., 0.};
	const double reference_upper_bound_dual_solution_positive[] = {1751., 0.};
	
	solve_instance(UNO_MINIMIZE, UNO_MULTIPLIER_NEGATIVE, reference_objective,
		reference_primal_solution, reference_constraint_dual_solution_negative,
		reference_lower_bound_dual_solution, reference_upper_bound_dual_solution_negative);
	printf("(UNO_MINIMIZE, UNO_MULTIPLIER_NEGATIVE) passed.\n");
	solve_instance(UNO_MINIMIZE, UNO_MULTIPLIER_POSITIVE, reference_objective,
		reference_primal_solution, reference_constraint_dual_solution_positive,
		reference_lower_bound_dual_solution, reference_upper_bound_dual_solution_positive);
	printf("(UNO_MINIMIZE, UNO_MULTIPLIER_POSITIVE) passed.\n");
	solve_instance(UNO_MAXIMIZE, UNO_MULTIPLIER_NEGATIVE, -reference_objective,
			reference_primal_solution, reference_constraint_dual_solution_positive,
			reference_lower_bound_dual_solution, reference_upper_bound_dual_solution_positive);
	printf("(UNO_MAXIMIZE, UNO_MULTIPLIER_NEGATIVE) passed.\n");
	solve_instance(UNO_MAXIMIZE, UNO_MULTIPLIER_POSITIVE, -reference_objective,
		reference_primal_solution, reference_constraint_dual_solution_negative,
		reference_lower_bound_dual_solution, reference_upper_bound_dual_solution_negative);
	printf("(UNO_MAXIMIZE, UNO_MULTIPLIER_POSITIVE) passed.\n");
	
	return 0;
}