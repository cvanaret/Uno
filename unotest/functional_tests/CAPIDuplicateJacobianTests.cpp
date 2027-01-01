// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// A Jacobian in coordinate format may contain duplicate entries: their values are summed (as for the Lagrangian
// Hessian). Every subproblem solver must see the summed entry, whatever the position of the duplicates and the base
// indexing of the model

#include <gtest/gtest.h>
#include <string>
#include <vector>
#include "CAPITestProblem.hpp"

using namespace uno;
using namespace uno::capi_test;

namespace {
   // min (x0 - 1)^2 + (x1 - 1)^2 s.t. -2 <= x0 + x1 <= 0.5, -4 <= x <= 4. Solution: x = (0.25, 0.25)
   struct JacobianLayout {
      std::string name;
      std::vector<uno_int> row_indices; // 0-based
      std::vector<uno_int> column_indices; // 0-based
      std::vector<double> values; // constant: the constraint is linear
   };

   uno_int objective(uno_int /*n*/, const double* x, double* objective_value, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      *objective_value = (x[0] - 1.)*(x[0] - 1.) + (x[1] - 1.)*(x[1] - 1.);
      return 0;
   }

   uno_int objective_gradient(uno_int /*n*/, const double* x, double* gradient, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      gradient[0] = 2.*(x[0] - 1.);
      gradient[1] = 2.*(x[1] - 1.);
      return 0;
   }

   uno_int sum_constraint(uno_int /*n*/, uno_int /*m*/, const double* x, double* values, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      values[0] = x[0] + x[1];
      return 0;
   }

   uno_int split_jacobian(uno_int /*n*/, uno_int /*m*/, uno_int number_jacobian_nonzeros, const double* /*x*/,
         double* values, uno_evaluation_context* /*context*/, void* user_data) {
      const auto* layout = static_cast<const JacobianLayout*>(user_data);
      // the callback receives the number of entries declared by the user (duplicates included)
      if (static_cast<size_t>(number_jacobian_nonzeros) != layout->values.size()) {
         return 1;
      }
      for (size_t index = 0; index < layout->values.size(); ++index) {
         values[index] = layout->values[index];
      }
      return 0;
   }

   uno_int hessian(uno_int /*n*/, uno_int /*m*/, uno_int /*nnz*/, const double* /*x*/, double objective_multiplier,
         const double* /*multipliers*/, double* values, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      values[0] = 2.*objective_multiplier;
      values[1] = 2.*objective_multiplier;
      return 0;
   }

   struct Outcome {
      uno_int optimization_status{-1};
      uno_int solution_status{-1};
      double x[2]{0., 0.};
      double constraint{0.};
   };

   Outcome solve(const JacobianLayout& layout, uno_int base_indexing, const char* preset, const char* qp_solver) {
      double variables_lower_bounds[] = {-4., -4.};
      double variables_upper_bounds[] = {4., 4.};
      double constraints_lower_bounds[] = {-2.};
      double constraints_upper_bounds[] = {0.5};
      double x0[] = {0., 0.};
      std::vector<uno_int> rows(layout.row_indices), columns(layout.column_indices);
      for (size_t index = 0; index < rows.size(); ++index) {
         rows[index] += base_indexing;
         columns[index] += base_indexing;
      }
      uno_int hessian_indices[] = {base_indexing, 1 + base_indexing};

      uno_model* model = new_model(UNO_PROBLEM_NONLINEAR, 2, variables_lower_bounds, variables_upper_bounds, base_indexing);
      EXPECT_EQ(uno_set_objective(model, UNO_MINIMIZE, objective, objective_gradient), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_constraints(model, 1, sum_constraint, constraints_lower_bounds, constraints_upper_bounds,
         static_cast<uno_int>(rows.size()), rows.data(), columns.data(), split_jacobian), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_lagrangian_hessian(model, 2, UNO_LOWER_TRIANGLE, hessian_indices, hessian_indices, hessian),
         UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_user_data(model, const_cast<JacobianLayout*>(&layout)), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_initial_primal_iterate(model, x0), UNO_STATUS_SUCCESS);

      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      EXPECT_EQ(uno_set_solver_preset(solver, preset), UNO_STATUS_SUCCESS);
      if (qp_solver != nullptr) {
         EXPECT_EQ(uno_set_solver_string_option(solver, "QP_solver", qp_solver), UNO_STATUS_SUCCESS);
      }
      uno_set_solver_integer_option(solver, "max_iterations", 100);
      Outcome outcome{};
      EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
      uno_get_optimization_status(solver, &outcome.optimization_status);
      uno_get_solution_status(solver, &outcome.solution_status);
      // the component index follows the base indexing of the model
      EXPECT_EQ(uno_get_primal_solution_component(solver, base_indexing, &outcome.x[0]), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_get_primal_solution_component(solver, 1 + base_indexing, &outcome.x[1]), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_get_solution_constraints(solver, 1, &outcome.constraint), UNO_STATUS_SUCCESS);
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return outcome;
   }

   const std::vector<JacobianLayout>& layouts() {
      static const std::vector<JacobianLayout> all{
         {"unique", {0, 0}, {0, 1}, {1., 1.}},
         {"adjacent duplicates", {0, 0, 0}, {0, 0, 1}, {0.5, 0.5, 1.}},
         {"separated duplicates", {0, 0, 0}, {0, 1, 0}, {0.5, 1., 0.5}},
         {"duplicates that cancel partially", {0, 0, 0, 0}, {1, 0, 1, 0}, {3., 2., -2., -1.}},
         {"triplicate", {0, 0, 0, 0}, {0, 1, 0, 0}, {0.25, 1., 0.25, 0.5}},
      };
      return all;
   }

   void check(const Outcome& outcome, const std::string& context) {
      EXPECT_EQ(outcome.optimization_status, UNO_OPTIMIZATION_SUCCESS) << context;
      EXPECT_EQ(outcome.solution_status, UNO_SOLUTION_FEASIBLE_KKT_POINT) << context;
      EXPECT_NEAR(outcome.x[0], 0.25, 1e-6) << context;
      EXPECT_NEAR(outcome.x[1], 0.25, 1e-6) << context;
      EXPECT_NEAR(outcome.constraint, 0.5, 1e-6) << context;
   }

   void solve_all_layouts(const char* preset, const char* qp_solver) {
      for (const JacobianLayout& layout: layouts()) {
         for (uno_int base_indexing: {UNO_ZERO_BASED_INDEXING, UNO_ONE_BASED_INDEXING}) {
            const std::string context = layout.name + ", base indexing " + std::to_string(base_indexing);
            check(solve(layout, base_indexing, preset, qp_solver), context);
         }
      }
   }
} // namespace

#if defined(HAS_BQPD)
TEST(CAPIDuplicateJacobianTests, BQPDSumsDuplicateEntries) {
   solve_all_layouts("filtersqp", "BQPD");
}
#endif

#if defined(HAS_HIGHS)
TEST(CAPIDuplicateJacobianTests, HiGHSSumsDuplicateEntries) {
   solve_all_layouts("filtersqp", "HIGHS");
}
#endif

#if defined(HAS_HSL) || defined(HAS_MA57) || defined(HAS_MA27) || defined(HAS_MUMPS) || defined(HAS_SPRAL) || defined(HAS_SMF)
TEST(CAPIDuplicateJacobianTests, InteriorPointSumsDuplicateEntries) {
   solve_all_layouts("ipopt", nullptr);
}
#endif
