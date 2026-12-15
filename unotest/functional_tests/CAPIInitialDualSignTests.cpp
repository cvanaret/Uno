// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The initial constraint multipliers are given in the user's conventions (optimization sense and Lagrangian sign
// convention), as the multipliers of the result: a multiplier of a result is unchanged when it is passed back as the
// initial multiplier of a solve without iterations, for both optimization senses and both sign conventions

#include <gtest/gtest.h>
#include <string>
#include "CAPITestProblem.hpp"

using namespace uno;
using namespace uno::capi_test;

namespace {
   // optimize x s.t. x = 2 (the multiplier of the constraint is nonzero)
   uno_int linear_objective(uno_int /*n*/, const double* x, double* objective_value, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      *objective_value = x[0];
      return 0;
   }

   uno_int linear_objective_gradient(uno_int /*n*/, const double* /*x*/, double* gradient, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      gradient[0] = 1.;
      return 0;
   }

   uno_int identity_constraint(uno_int /*n*/, uno_int /*m*/, const double* x, double* values, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      values[0] = x[0];
      return 0;
   }

   uno_int identity_jacobian(uno_int /*n*/, uno_int /*m*/, uno_int /*nnz*/, const double* /*x*/, double* values,
         uno_evaluation_context* /*context*/, void* /*user_data*/) {
      values[0] = 1.;
      return 0;
   }

   // returns the constraint multiplier of the result; initial_dual: nullptr for none
   double solve(uno_int optimization_sense, uno_int sign_convention, const double* initial_dual, uno_int max_iterations) {
      double x0[] = {2.};
      double bounds[] = {2.};
      uno_int zero[] = {0};
      uno_model* model = new_model(UNO_PROBLEM_LINEAR, 1, nullptr, nullptr, UNO_ZERO_BASED_INDEXING);
      EXPECT_EQ(uno_set_objective(model, optimization_sense, linear_objective, linear_objective_gradient), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_constraints(model, 1, identity_constraint, bounds, bounds, 1, zero, zero, identity_jacobian),
         UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_lagrangian_sign_convention(model, sign_convention), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_initial_primal_iterate(model, x0), UNO_STATUS_SUCCESS);
      if (initial_dual != nullptr) {
         EXPECT_EQ(uno_set_initial_dual_iterate(model, initial_dual), UNO_STATUS_SUCCESS);
      }
      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      uno_set_solver_preset(solver, available_preset());
      uno_set_solver_integer_option(solver, "max_iterations", max_iterations);
      EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
      double multiplier{0.};
      EXPECT_EQ(uno_get_constraint_dual_solution_component(solver, 0, &multiplier), UNO_STATUS_SUCCESS);
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return multiplier;
   }

   class CAPIInitialDualSign: public ::testing::TestWithParam<std::tuple<uno_int, uno_int>> {
   protected:
      void SetUp() override {
         if (available_preset() == nullptr) {
            GTEST_SKIP() << "no subproblem solver available";
         }
      }
   };

   std::string describe(uno_int optimization_sense, uno_int sign_convention) {
      return std::string(optimization_sense == UNO_MINIMIZE ? "minimize" : "maximize") + ", " +
         (sign_convention == UNO_MULTIPLIER_NEGATIVE ? "negative" : "positive") + " convention";
   }
} // namespace

// without iterations, the initial multiplier is returned unchanged
TEST_P(CAPIInitialDualSign, InitialMultiplierIsReturnedUnchanged) {
   const auto [optimization_sense, sign_convention] = this->GetParam();
   const double initial_dual[] = {2.};
   EXPECT_DOUBLE_EQ(solve(optimization_sense, sign_convention, initial_dual, 0), 2.) <<
      describe(optimization_sense, sign_convention);
}

// the multiplier of a solution, passed back as initial multiplier, is unchanged
TEST_P(CAPIInitialDualSign, MultiplierOfResultRoundTrips) {
   const auto [optimization_sense, sign_convention] = this->GetParam();
   const double multiplier = solve(optimization_sense, sign_convention, nullptr, 1000);
   ASSERT_NE(multiplier, 0.) << describe(optimization_sense, sign_convention);
   const double initial_dual[] = {multiplier};
   EXPECT_DOUBLE_EQ(solve(optimization_sense, sign_convention, initial_dual, 0), multiplier) <<
      describe(optimization_sense, sign_convention);
}

INSTANTIATE_TEST_SUITE_P(, CAPIInitialDualSign, ::testing::Combine(
   ::testing::Values(UNO_MINIMIZE, UNO_MAXIMIZE),
   ::testing::Values(UNO_MULTIPLIER_NEGATIVE, UNO_MULTIPLIER_POSITIVE)));
