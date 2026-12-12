// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Tests of the construction of a model through the C API

#include <gtest/gtest.h>
#include <optional>
#include "CAPITestProblem.hpp"

using namespace uno;
using namespace uno::capi_test;

namespace {
   // min (x - 3)^2 s.t. lb <= x <= ub (as a general constraint c(x) = x)
   uno_int shifted_square(uno_int /*n*/, const double* x, uno_evaluation_context* /*context*/, double* objective_value,
         void* /*user_data*/) {
      *objective_value = (x[0] - 3.)*(x[0] - 3.);
      return 0;
   }

   uno_int shifted_square_gradient(uno_int /*n*/, const double* x, uno_evaluation_context* /*context*/, double* gradient,
         void* /*user_data*/) {
      gradient[0] = 2.*(x[0] - 3.);
      return 0;
   }

   uno_int identity_constraint(uno_int /*n*/, uno_int /*m*/, const double* x, uno_evaluation_context* /*context*/, double* values,
         void* /*user_data*/) {
      values[0] = x[0];
      return 0;
   }

   uno_int identity_jacobian(uno_int /*n*/, uno_int /*m*/, uno_int /*nnz*/, const double* /*x*/, uno_evaluation_context* /*context*/,
         double* values, void* /*user_data*/) {
      values[0] = 1.;
      return 0;
   }

   uno_int shifted_square_hessian(uno_int /*n*/, uno_int /*m*/, uno_int /*nnz*/, const double* /*x*/, uno_evaluation_context* /*context*/,
         double objective_multiplier, const double* /*multipliers*/, double* values, void* /*user_data*/) {
      values[0] = 2.*objective_multiplier;
      return 0;
   }

   // solves the problem and returns the primal solution (nullopt if the solve fails)
   std::optional<double> solve_with_constraint_bounds(const double* lower_bound, const double* upper_bound) {
      double x0[] = {0.};
      uno_int zero[] = {0};
      uno_model* model = new_model(UNO_PROBLEM_NONLINEAR, 1, nullptr, nullptr, UNO_ZERO_BASED_INDEXING);
      uno_set_objective(model, UNO_MINIMIZE, shifted_square, shifted_square_gradient);
      uno_set_constraints(model, 1, identity_constraint, lower_bound, upper_bound, 1, zero, zero, identity_jacobian);
      uno_set_lagrangian_hessian(model, 1, UNO_LOWER_TRIANGLE, zero, zero, shifted_square_hessian);
      uno_set_initial_primal_iterate(model, x0);
      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      uno_set_solver_preset(solver, available_preset());
      std::optional<double> solution{};
      uno_int status{-1};
      double x{0.};
      if (uno_optimize(solver, model) == UNO_STATUS_SUCCESS &&
            uno_get_optimization_status(solver, &status) == UNO_STATUS_SUCCESS && status == UNO_OPTIMIZATION_SUCCESS &&
            uno_get_primal_solution_component(solver, 0, &x) == UNO_STATUS_SUCCESS) {
         solution = x;
      }
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return solution;
   }

   class CAPIModelTests: public ::testing::Test {
   protected:
      void SetUp() override {
         if (available_preset() == nullptr) {
            GTEST_SKIP() << "no subproblem solver available";
         }
      }
   };
} // namespace

// NULL constraint bounds are infinite, as NULL variable bounds: the constraint is inactive
TEST_F(CAPIModelTests, NullConstraintBoundsAreInfinite) {
   const std::optional<double> x = solve_with_constraint_bounds(nullptr, nullptr);
   ASSERT_TRUE(x.has_value());
   EXPECT_NEAR(*x, 3., 1e-6);
}

TEST_F(CAPIModelTests, NullConstraintLowerBoundIsMinusInfinity) {
   // the constraint x <= -1 is active (a lower bound of 0 would make the problem infeasible)
   const double upper_bound[] = {-1.};
   const std::optional<double> x = solve_with_constraint_bounds(nullptr, upper_bound);
   ASSERT_TRUE(x.has_value());
   EXPECT_NEAR(*x, -1., 1e-6);
}

TEST_F(CAPIModelTests, NullConstraintUpperBoundIsPlusInfinity) {
   const double lower_bound[] = {1.};
   const std::optional<double> x = solve_with_constraint_bounds(lower_bound, nullptr);
   ASSERT_TRUE(x.has_value());
   EXPECT_NEAR(*x, 3., 1e-6);
}

// regression: finite bounds are taken into account
TEST_F(CAPIModelTests, FiniteConstraintBoundsAreEnforced) {
   const double lower_bound[] = {-1.};
   const double upper_bound[] = {2.};
   const std::optional<double> x = solve_with_constraint_bounds(lower_bound, upper_bound);
   ASSERT_TRUE(x.has_value());
   EXPECT_NEAR(*x, 2., 1e-6);
}

// the Lagrangian Hessian setter replaces the whole Hessian and never changes the problem type declared by the user: a
// nonlinear model with an empty (zero) Hessian is not turned into an LP (whose Hessian model would be overridden by the
// zero Hessian)
TEST_F(CAPIModelTests, EmptyHessianDoesNotChangeTheProblemType) {
   uno_model* model = create_hs015_model();
   ASSERT_NE(model, nullptr);
   ASSERT_EQ(uno_set_lagrangian_hessian(model, 0, UNO_LOWER_TRIANGLE, nullptr, nullptr, nullptr), UNO_STATUS_SUCCESS);
   uno_solver* solver = new_solver();
   uno_set_solver_string_option(solver, "logger", "SILENT");
   uno_set_solver_preset(solver, available_preset());
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   const char* hessian_model{nullptr};
   ASSERT_EQ(uno_get_solver_string_option(solver, "hessian_model", &hessian_model), UNO_STATUS_SUCCESS);
   // no Hessian available: L-BFGS, not the zero Hessian of an LP
   EXPECT_STREQ(hessian_model, "LBFGS");
   uno_int status{-1};
   ASSERT_EQ(uno_get_optimization_status(solver, &status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(status, UNO_OPTIMIZATION_SUCCESS);

   // setting a Hessian again restores the exact Hessian
   uno_int rows[] = {0, 1, 1};
   uno_int columns[] = {0, 0, 1};
   ASSERT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, rows, columns, lagrangian_hessian), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_get_solver_string_option(solver, "hessian_model", &hessian_model), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(hessian_model, "exact");
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

// an incomplete model (a missing callback for a declared element) is rejected: it would silently be evaluated as zero
// functions or derivatives
TEST(CAPIIncompleteModelTests, MissingCallbacksAreInvalidModels) {
   uno_int jacobian_rows[] = {0, 1, 0, 1};
   uno_int jacobian_columns[] = {0, 0, 1, 1};
   uno_int hessian_rows[] = {0, 1, 1};
   uno_int hessian_columns[] = {0, 0, 1};
   const auto expect_invalid_model = [](uno_model* model) {
      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_INVALID_MODEL);
      uno_destroy_solver(solver);
      uno_destroy_model(model);
   };
   // objective without gradient
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_objective(model, UNO_MINIMIZE, objective_function, nullptr), UNO_STATUS_SUCCESS);
   expect_invalid_model(model);
   // constraints without constraint functions
   model = create_hs015_model();
   ASSERT_EQ(uno_set_constraints(model, 2, nullptr, nullptr, nullptr, 4, jacobian_rows, jacobian_columns, jacobian),
      UNO_STATUS_SUCCESS);
   expect_invalid_model(model);
   // Jacobian nonzeros without Jacobian
   model = create_hs015_model();
   ASSERT_EQ(uno_set_constraints(model, 2, constraint_functions, nullptr, nullptr, 4, jacobian_rows, jacobian_columns,
      nullptr), UNO_STATUS_SUCCESS);
   expect_invalid_model(model);
   // Hessian nonzeros without Hessian
   model = create_hs015_model();
   ASSERT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns, nullptr),
      UNO_STATUS_SUCCESS);
   expect_invalid_model(model);
}

namespace {
   // Hessian-vector product of hs015 (see lagrangian_hessian)
   uno_int hs015_hessian_operator(uno_int /*number_variables*/, uno_int /*number_constraints*/, const double* x,
         uno_evaluation_context* /*context*/, double objective_multiplier, const double* multipliers, const double* vector,
         double* result, void* /*user_data*/) {
      const double h00 = objective_multiplier*(1200.*x[0]*x[0] - 400.*x[1] + 2.);
      const double h10 = -400.*objective_multiplier*x[0] - multipliers[0];
      const double h11 = 200.*objective_multiplier - 2.*multipliers[1];
      result[0] = h00*vector[0] + h10*vector[1];
      result[1] = h10*vector[0] + h11*vector[1];
      return 0;
   }
}

// a Hessian provided as an operator only (matrix-free) completes the model. The solve itself requires a subproblem
// solver that uses the operator (BQPD): HiGHS needs an explicit Hessian matrix
TEST(CAPIIncompleteModelTests, HessianOperatorCompletesTheModel) {
   uno_int hessian_rows[] = {0, 1, 1};
   uno_int hessian_columns[] = {0, 0, 1};
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns, nullptr),
      UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_lagrangian_hessian_operator(model, hs015_hessian_operator), UNO_STATUS_SUCCESS);
   uno_solver* solver = new_solver();
   uno_set_solver_string_option(solver, "logger", "SILENT");
   uno_set_solver_preset(solver, "filtersqp");
#ifdef HAS_BQPD
   uno_set_solver_string_option(solver, "QP_solver", "BQPD");
#endif
   // the model is accepted (not UNO_STATUS_INVALID_MODEL)
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
#ifdef HAS_BQPD
   uno_int status{};
   ASSERT_EQ(uno_get_optimization_status(solver, &status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(status, UNO_OPTIMIZATION_SUCCESS);
#endif
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

namespace {
   // optimizes hs015 whose model was modified by "modify"; returns the status of uno_optimize
   template <typename Modifier>
   uno_int optimize_modified_hs015(Modifier&& modify) {
      uno_model* model = create_hs015_model();
      modify(model);
      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      uno_set_solver_preset(solver, available_preset());
      const uno_int status = uno_optimize(solver, model);
      // no result
      uno_int optimization_status{-1};
      if (status != UNO_STATUS_SUCCESS) {
         EXPECT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_NOT_AVAILABLE);
      }
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return status;
   }
} // namespace

// invalid bounds and initial points are rejected: a model with a variable lower bound greater than its upper bound
// was "solved" successfully, at a point that violates the bound
TEST(CAPIInvalidModelTests, InvalidBoundsAreInvalidModels) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   const double nan = std::nan("");
   // variable bounds (x0 <= 0.5 in hs015)
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_variable_lower_bound(model, 0, 2.); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([&](uno_model* model) { uno_set_variable_lower_bound(model, 1, nan); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([&](uno_model* model) { uno_set_variable_upper_bound(model, 1, nan); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_variable_lower_bound(model, 1, Inf); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_variable_lower_bound(model, 1, UNO_INFINITY); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_variable_upper_bound(model, 1, -Inf); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_variable_upper_bound(model, 1, -UNO_INFINITY); }), UNO_STATUS_INVALID_MODEL);
   // constraint bounds (1 <= c0(x) in hs015)
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_constraint_upper_bound(model, 0, 0.); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([&](uno_model* model) { uno_set_constraint_lower_bound(model, 1, nan); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_constraint_lower_bound(model, 1, Inf); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_constraint_upper_bound(model, 1, -Inf); }), UNO_STATUS_INVALID_MODEL);
   // initial points
   EXPECT_EQ(optimize_modified_hs015([&](uno_model* model) { uno_set_initial_primal_iterate_component(model, 0, nan); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) { uno_set_initial_primal_iterate_component(model, 1, Inf); }), UNO_STATUS_INVALID_MODEL);
   EXPECT_EQ(optimize_modified_hs015([&](uno_model* model) { uno_set_initial_dual_iterate_component(model, 1, nan); }), UNO_STATUS_INVALID_MODEL);
}

// valid bounds: equal (fixed variable, equality constraint) and infinite bounds
TEST(CAPIInvalidModelTests, EqualAndInfiniteBoundsAreValid) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   EXPECT_EQ(optimize_modified_hs015([](uno_model* model) {
      uno_set_variable_lower_bound(model, 0, 0.5);
      uno_set_constraint_upper_bound(model, 1, 10.);
      uno_set_constraint_lower_bound(model, 1, 10.);
      uno_set_variable_lower_bound(model, 1, -UNO_INFINITY);
      uno_set_variable_upper_bound(model, 1, UNO_INFINITY);
   }), UNO_STATUS_SUCCESS);
}
