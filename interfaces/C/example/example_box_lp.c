// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Solves a box-constrained LP with the C API of Uno:
//    min  x0 - 2 x1 + 0.5 x2
//    s.t. -1 <= x0 <= 1, 0 <= x1 <= 3, 2 <= x2 <= 4
// whose solution is x* = (-1, 3, 2), f(x*) = -6.
// Uno solves it with its own box LP solver: no third-party solver is required.

#include <math.h>
#include <stdio.h>
#include "uno/Uno_C_API.h"

static const double costs[] = {1., -2., 0.5};

static uno_int objective(uno_int number_variables, const double* x, double* objective_value,
      uno_evaluation_context* context, void* user_data) {
   (void)context; (void)user_data;
   double value = 0.;
   for (uno_int index = 0; index < number_variables; ++index) {
      value += costs[index]*x[index];
   }
   *objective_value = value;
   return 0;
}

static uno_int objective_gradient(uno_int number_variables, const double* x, double* gradient,
      uno_evaluation_context* context, void* user_data) {
   (void)x; (void)context; (void)user_data;
   for (uno_int index = 0; index < number_variables; ++index) {
      gradient[index] = costs[index];
   }
   return 0;
}

// exits with a nonzero code if the status is not UNO_STATUS_SUCCESS
static int check(uno_int status, const char* function_name) {
   if (status != UNO_STATUS_SUCCESS) {
      fprintf(stderr, "%s failed: %s\n", function_name, uno_status_message(status));
      return 0;
   }
   return 1;
}

int main(void) {
   uno_int major, minor, patch;
   uno_get_version(&major, &minor, &patch);
   printf("Uno v%d.%d.%d\n", (int)major, (int)minor, (int)patch);

   double lower_bounds[] = {-1., 0., 2.};
   double upper_bounds[] = {1., 3., 4.};
   double x0[] = {0., 1., 3.};
   uno_model* model = NULL;
   if (!check(uno_create_model(UNO_PROBLEM_LINEAR, 3, lower_bounds, upper_bounds, UNO_ZERO_BASED_INDEXING, &model),
         "uno_create_model") ||
         !check(uno_set_model_name(model, "box_lp"), "uno_set_model_name") ||
         !check(uno_set_objective(model, UNO_MINIMIZE, objective, objective_gradient), "uno_set_objective") ||
         !check(uno_set_initial_primal_iterate(model, x0), "uno_set_initial_primal_iterate")) {
      return 1;
   }

   uno_solver* solver = NULL;
   if (!check(uno_create_solver(&solver), "uno_create_solver") ||
         // trust-region SLP: the subproblems are box LPs, solved by Uno's box LP solver
         !check(uno_set_solver_preset(solver, "filterslp"), "uno_set_solver_preset") ||
         !check(uno_optimize(solver, model), "uno_optimize")) {
      return 1;
   }

   const char* method_description = NULL;
   uno_int optimization_status = -1, solution_status = -1;
   double solution_objective = NAN;
   double primal_solution[3] = {NAN, NAN, NAN};
   if (!check(uno_get_method_description(solver, &method_description), "uno_get_method_description") ||
         !check(uno_get_optimization_status(solver, &optimization_status), "uno_get_optimization_status") ||
         !check(uno_get_solution_status(solver, &solution_status), "uno_get_solution_status") ||
         !check(uno_get_solution_objective(solver, &solution_objective), "uno_get_solution_objective") ||
         !check(uno_get_primal_solution(solver, 3, primal_solution), "uno_get_primal_solution")) {
      return 1;
   }
   printf("Method used: %s\n", method_description);
   printf("Solution objective = %g\n", solution_objective);
   printf("Primal solution: %g %g %g\n", primal_solution[0], primal_solution[1], primal_solution[2]);

   const double expected_solution[] = {-1., 3., 2.};
   int success = (optimization_status == UNO_OPTIMIZATION_SUCCESS) &&
      (solution_status == UNO_SOLUTION_FEASIBLE_KKT_POINT) && (fabs(solution_objective + 6.) <= 1e-8);
   for (int index = 0; index < 3; ++index) {
      success = success && (fabs(primal_solution[index] - expected_solution[index]) <= 1e-8);
   }
   uno_destroy_solver(solver);
   uno_destroy_model(model);
   if (!success) {
      fprintf(stderr, "Unexpected result: optimization status %d, solution status %d\n", (int)optimization_status,
         (int)solution_status);
      return 1;
   }
   printf("Success\n");
   return 0;
}
