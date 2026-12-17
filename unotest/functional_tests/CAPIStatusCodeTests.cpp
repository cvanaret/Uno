// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The model and solver setters of the C API return status codes (0 upon success), like the options, result and
// optimize functions

#include <gtest/gtest.h>
#include <limits>
#include <set>
#include <string>
#include <type_traits>
#include "CAPITestProblem.hpp"

using namespace uno::capi_test;

#define UNO_RETURNS_STATUS(call) static_assert(std::is_same_v<decltype(call), uno_int>, #call " must return uno_int")

UNO_RETURNS_STATUS(uno_set_model_name(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_variables_lower_bounds(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_variables_upper_bounds(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_variable_lower_bound(nullptr, 0, 0.));
UNO_RETURNS_STATUS(uno_set_variable_upper_bound(nullptr, 0, 0.));
UNO_RETURNS_STATUS(uno_set_objective(nullptr, 0, nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_constraints(nullptr, 0, nullptr, nullptr, nullptr, 0, nullptr, nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_constraints_lower_bounds(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_constraints_upper_bounds(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_constraint_lower_bound(nullptr, 0, 0.));
UNO_RETURNS_STATUS(uno_set_constraint_upper_bound(nullptr, 0, 0.));
UNO_RETURNS_STATUS(uno_set_jacobian_operator(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_jacobian_transposed_operator(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_lagrangian_hessian(nullptr, 0, 'L', nullptr, nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_lagrangian_hessian_operator(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_lagrangian_sign_convention(nullptr, 0));
UNO_RETURNS_STATUS(uno_set_user_data(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_initial_primal_iterate_component(nullptr, 0, 0.));
UNO_RETURNS_STATUS(uno_set_initial_dual_iterate_component(nullptr, 0, 0.));
UNO_RETURNS_STATUS(uno_set_initial_primal_iterate(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_initial_dual_iterate(nullptr, nullptr));
UNO_RETURNS_STATUS(uno_set_solver_callbacks(nullptr, nullptr, nullptr, nullptr));

namespace {
   class CAPIStatusCodeTests: public ::testing::Test {
   protected:
      void SetUp() override {
         this->model = create_hs015_model();
         ASSERT_NE(this->model, nullptr);
      }

      void TearDown() override {
         uno_destroy_model(this->model);
      }

      uno_model* model{nullptr};
   };
} // namespace

TEST_F(CAPIStatusCodeTests, SuccessIsZero) {
   EXPECT_EQ(UNO_STATUS_SUCCESS, 0);
   const double bounds[] = {-1., -1.};
   const double x0[] = {0., 0.};
   EXPECT_EQ(uno_set_model_name(this->model, "hs015"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_variables_lower_bounds(this->model, bounds), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_variable_upper_bound(this->model, 0, 0.5), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_objective(this->model, UNO_MINIMIZE, objective_function, objective_gradient), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_constraint_lower_bound(this->model, 1, 0.), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_lagrangian_sign_convention(this->model, UNO_MULTIPLIER_POSITIVE), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_user_data(this->model, nullptr), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_initial_primal_iterate(this->model, x0), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_initial_dual_iterate_component(this->model, 1, 0.), UNO_STATUS_SUCCESS);
}

TEST_F(CAPIStatusCodeTests, NullModelIsInvalidArgument) {
   EXPECT_EQ(uno_set_model_name(nullptr, "hs015"), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_objective(nullptr, UNO_MINIMIZE, objective_function, objective_gradient), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_variable_lower_bound(nullptr, 0, 0.), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_user_data(nullptr, nullptr), UNO_STATUS_INVALID_ARGUMENT);
}

TEST_F(CAPIStatusCodeTests, NullArrayIsInvalidArgument) {
   EXPECT_EQ(uno_set_initial_primal_iterate(this->model, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_initial_dual_iterate(this->model, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_variables_lower_bounds(this->model, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_constraints_upper_bounds(this->model, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   // a positive number of Jacobian nonzeros requires the sparsity pattern
   EXPECT_EQ(uno_set_constraints(this->model, 2, constraint_functions, nullptr, nullptr, 4, nullptr, nullptr, jacobian),
      UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_constraints(this->model, 0, constraint_functions, nullptr, nullptr, 0, nullptr, nullptr, jacobian),
      UNO_STATUS_INVALID_ARGUMENT);
}

TEST_F(CAPIStatusCodeTests, OutOfRangeIndexIsInvalidIndex) {
   EXPECT_EQ(uno_set_variable_lower_bound(this->model, 2, 0.), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_variable_upper_bound(this->model, -1, 0.), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_constraint_lower_bound(this->model, 2, 0.), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_initial_primal_iterate_component(this->model, 2, 0.), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_initial_dual_iterate_component(this->model, 2, 0.), UNO_STATUS_INVALID_INDEX);
}

// the sparsity patterns are checked against the dimensions of the matrices (after the shift of the base indexing)
TEST_F(CAPIStatusCodeTests, OutOfRangeSparsityIsInvalidIndex) {
   uno_int rows[] = {0, 1, 0, 2}; // row 2 >= m
   uno_int columns[] = {0, 0, 1, 1};
   EXPECT_EQ(uno_set_constraints(this->model, 2, constraint_functions, nullptr, nullptr, 4, rows, columns, jacobian),
      UNO_STATUS_INVALID_INDEX);
   uno_int negative_rows[] = {0, 1, 0, -1};
   EXPECT_EQ(uno_set_constraints(this->model, 2, constraint_functions, nullptr, nullptr, 4, negative_rows, columns,
      jacobian), UNO_STATUS_INVALID_INDEX);
   uno_int hessian_rows[] = {0, 1, 2}; // row 2 >= n
   uno_int hessian_columns[] = {0, 0, 1};
   EXPECT_EQ(uno_set_lagrangian_hessian(this->model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns,
      lagrangian_hessian), UNO_STATUS_INVALID_INDEX);
}

TEST(CAPISparsityTests, OneBasedSparsityIsShiftedBeforeTheRangeCheck) {
   uno_model* model = new_model(UNO_PROBLEM_NONLINEAR, 2, nullptr, nullptr, UNO_ONE_BASED_INDEXING);
   ASSERT_NE(model, nullptr);
   uno_int rows[] = {1, 2, 1, 2};
   uno_int columns[] = {1, 1, 2, 2};
   EXPECT_EQ(uno_set_constraints(model, 2, constraint_functions, nullptr, nullptr, 4, rows, columns, jacobian),
      UNO_STATUS_SUCCESS);
   uno_int zero_based_rows[] = {0, 1, 0, 1}; // index 0 is out of range in 1-based indexing
   EXPECT_EQ(uno_set_constraints(model, 2, constraint_functions, nullptr, nullptr, 4, zero_based_rows, columns, jacobian),
      UNO_STATUS_INVALID_INDEX);
   uno_int hessian_rows[] = {1, 2, 2};
   uno_int hessian_columns[] = {1, 1, 2};
   EXPECT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns, lagrangian_hessian),
      UNO_STATUS_SUCCESS);
   uno_int hessian_columns_too_large[] = {1, 1, 3};
   EXPECT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns_too_large,
      lagrangian_hessian), UNO_STATUS_INVALID_INDEX);
   uno_destroy_model(model);
}

// with 1-based indexing, the smallest index is rejected without overflowing when shifted by the base indexing
TEST(CAPISparsityTests, SmallestIndexIsInvalidWithOneBasedIndexing) {
   constexpr uno_int smallest_index = std::numeric_limits<uno_int>::min();
   uno_model* model = new_model(UNO_PROBLEM_NONLINEAR, 2, nullptr, nullptr, UNO_ONE_BASED_INDEXING);
   ASSERT_NE(model, nullptr);
   uno_int rows[] = {1, 2, 1, smallest_index};
   uno_int columns[] = {1, 1, 2, 2};
   EXPECT_EQ(uno_set_constraints(model, 2, constraint_functions, nullptr, nullptr, 4, rows, columns, jacobian),
      UNO_STATUS_INVALID_INDEX);
   uno_int hessian_rows[] = {1, 2, 2};
   uno_int hessian_columns[] = {1, smallest_index, 2};
   EXPECT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns, lagrangian_hessian),
      UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_variable_lower_bound(model, smallest_index, 0.), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_variable_upper_bound(model, smallest_index, 0.), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_set_initial_primal_iterate_component(model, smallest_index, 0.), UNO_STATUS_INVALID_INDEX);
   uno_destroy_model(model);
}

// a Hessian entry given in the other triangle than the declared one is mirrored into the declared triangle: the solve
// is the same as with the declared triangle
TEST(CAPISparsityTests, HessianEntryOutsideTheDeclaredTriangleIsMirrored) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   uno_model* model = create_hs015_model();
   ASSERT_NE(model, nullptr);
   uno_int hessian_rows[] = {0, 0, 1}; // (0, 1) lies in the upper triangle
   uno_int hessian_columns[] = {0, 1, 1};
   ASSERT_EQ(uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns, lagrangian_hessian),
      UNO_STATUS_SUCCESS);
   uno_solver* solver = new_solver();
   uno_set_solver_string_option(solver, "logger", "SILENT");
   uno_set_solver_preset(solver, available_preset());
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   uno_int status{-1};
   ASSERT_EQ(uno_get_optimization_status(solver, &status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(status, UNO_OPTIMIZATION_SUCCESS);
   double objective{0.};
   ASSERT_EQ(uno_get_solution_objective(solver, &objective), UNO_STATUS_SUCCESS);
   EXPECT_NEAR(objective, 306.5, 1e-4);
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

TEST_F(CAPIStatusCodeTests, InvalidValueIsInvalidValue) {
   EXPECT_EQ(uno_set_objective(this->model, 2, objective_function, objective_gradient), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_lagrangian_sign_convention(this->model, 0), UNO_STATUS_INVALID_VALUE);
   uno_int indices[] = {0};
   EXPECT_EQ(uno_set_lagrangian_hessian(this->model, 1, 'X', indices, indices, lagrangian_hessian), UNO_STATUS_INVALID_VALUE);
}

TEST(CAPISolverStatusCodes, SolverCallbacks) {
   EXPECT_EQ(UNO_STATUS_SUCCESS, 0);
   uno_solver* solver = new_solver();
   ASSERT_NE(solver, nullptr);
   EXPECT_EQ(uno_set_solver_callbacks(nullptr, nullptr, nullptr, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_callbacks(solver, nullptr, nullptr, nullptr), UNO_STATUS_SUCCESS);
   uno_destroy_solver(solver);
}

TEST(CAPIStatusCodes, OneStatusEnumerationWithDistinctCodes) {
   const uno_int statuses[] = {UNO_STATUS_SUCCESS, UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX,
      UNO_STATUS_INVALID_VALUE, UNO_STATUS_NOT_FOUND, UNO_STATUS_WRONG_TYPE, UNO_STATUS_INVALID_FILE, UNO_STATUS_NOT_SET,
      UNO_STATUS_NOT_AVAILABLE, UNO_STATUS_INVALID_MODEL, UNO_STATUS_INVALID_OPTIONS, UNO_STATUS_BUSY, UNO_STATUS_ERROR};
   EXPECT_EQ(UNO_STATUS_SUCCESS, 0);
   std::set<uno_int> codes;
   std::set<std::string> messages;
   for (uno_int status: statuses) {
      codes.insert(status);
      const char* message = uno_status_message(status);
      ASSERT_NE(message, nullptr);
      EXPECT_STRNE(message, "unknown status");
      messages.insert(message);
   }
   const size_t number_statuses = sizeof(statuses) / sizeof(statuses[0]);
   EXPECT_EQ(codes.size(), number_statuses);
   EXPECT_EQ(messages.size(), number_statuses);
}

TEST(CAPIStatusCodes, MessageOfUnknownStatus) {
   EXPECT_STREQ(uno_status_message(-1), "unknown status");
   EXPECT_STREQ(uno_status_message(UNO_STATUS_ERROR + 1), "unknown status");
   EXPECT_STREQ(uno_status_message(UNO_STATUS_NOT_FOUND), "the option does not exist");
}
