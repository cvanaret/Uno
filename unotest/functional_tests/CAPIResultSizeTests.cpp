// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The vector getters of the result take the size of the destination array: a size that differs from the dimension of
// the result (e.g. that of another model solved by the same solver) is rejected before anything is written

#include <gtest/gtest.h>
#include <vector>
#include "CAPITestProblem.hpp"

using namespace uno;
using namespace uno::capi_test;

namespace {
   constexpr double sentinel = 42.;

   // min (x - 3)^2 without constraints: 1 variable, 0 constraints
   uno_int square(uno_int /*n*/, const double* x, double* objective_value, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      *objective_value = (x[0] - 3.)*(x[0] - 3.);
      return 0;
   }

   uno_int square_gradient(uno_int /*n*/, const double* x, double* gradient, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      gradient[0] = 2.*(x[0] - 3.);
      return 0;
   }

   uno_int square_hessian(uno_int /*n*/, uno_int /*m*/, uno_int /*nnz*/, const double* /*x*/, double objective_multiplier,
         const double* /*multipliers*/, double* values, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      values[0] = 2.*objective_multiplier;
      return 0;
   }

   uno_model* create_one_variable_model() {
      uno_int zero[] = {0};
      double x0[] = {0.};
      uno_model* model = new_model(UNO_PROBLEM_NONLINEAR, 1, nullptr, nullptr, UNO_ZERO_BASED_INDEXING);
      uno_set_objective(model, UNO_MINIMIZE, square, square_gradient);
      uno_set_lagrangian_hessian(model, 1, UNO_LOWER_TRIANGLE, zero, zero, square_hessian);
      uno_set_initial_primal_iterate(model, x0);
      return model;
   }

   class CAPIResultSizeTests: public ::testing::Test {
   protected:
      void SetUp() override {
         if (available_preset() == nullptr) {
            GTEST_SKIP() << "no subproblem solver available";
         }
         this->solver = new_solver();
         uno_set_solver_string_option(this->solver, "logger", "SILENT");
         uno_set_solver_preset(this->solver, available_preset());
      }

      void TearDown() override {
         uno_destroy_solver(this->solver);
      }

      uno_solver* solver{nullptr};
   };

   // calls the five vector getters with arrays of the given sizes, and checks the status and the untouched entries
   void check_vector_getters(uno_solver* solver, uno_int number_variables, uno_int number_constraints,
         uno_int expected_status) {
      const auto check = [&](auto getter, uno_int size) {
         std::vector<double> values(static_cast<size_t>(size) + 1, sentinel); // one guard entry
         EXPECT_EQ(getter(solver, size, values.data()), expected_status) << "size " << size;
         if (expected_status != UNO_STATUS_SUCCESS) {
            for (double value: values) {
               EXPECT_EQ(value, sentinel) << "a rejected call wrote into the array";
            }
         }
         EXPECT_EQ(values.back(), sentinel) << "the getter wrote past the given size";
      };
      check(uno_get_primal_solution, number_variables);
      check(uno_get_lower_bound_dual_solution, number_variables);
      check(uno_get_upper_bound_dual_solution, number_variables);
      check(uno_get_constraint_dual_solution, number_constraints);
      check(uno_get_solution_constraints, number_constraints);
   }
} // namespace

// the dimensions of the model are the sizes of the vectors of the result
TEST_F(CAPIResultSizeTests, DimensionsOfTheModel) {
   uno_model* model = create_hs015_model();
   uno_int number_variables{-1}, number_constraints{-1};
   ASSERT_EQ(uno_get_model_number_variables(model, &number_variables), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_get_model_number_constraints(model, &number_constraints), UNO_STATUS_SUCCESS);
   EXPECT_EQ(number_variables, 2);
   EXPECT_EQ(number_constraints, 2);
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   check_vector_getters(this->solver, number_variables, number_constraints, UNO_STATUS_SUCCESS);
   uno_destroy_model(model);
}

// the number of constraints is 0 until the constraints are set
TEST(CAPIModelDimensionTests, ConstraintsSetAfterTheCreation) {
   uno_model* model = create_one_variable_model();
   uno_int number_variables{-1}, number_constraints{-1};
   EXPECT_EQ(uno_get_model_number_variables(model, &number_variables), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_model_number_constraints(model, &number_constraints), UNO_STATUS_SUCCESS);
   EXPECT_EQ(number_variables, 1);
   EXPECT_EQ(number_constraints, 0);
   const auto constraints = [](uno_int, uno_int, const double* x, double* values, uno_evaluation_context*, void*) -> uno_int {
      values[0] = values[1] = values[2] = x[0];
      return 0;
   };
   const auto jacobian = [](uno_int, uno_int, uno_int, const double*, double* values, uno_evaluation_context*, void*) -> uno_int {
      values[0] = values[1] = values[2] = 1.;
      return 0;
   };
   const uno_int rows[] = {0, 1, 2};
   const uno_int columns[] = {0, 0, 0};
   ASSERT_EQ(uno_set_constraints(model, 3, constraints, nullptr, nullptr, 3, rows, columns, jacobian), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_model_number_constraints(model, &number_constraints), UNO_STATUS_SUCCESS);
   EXPECT_EQ(number_constraints, 3);
   uno_destroy_model(model);
}

TEST(CAPIModelDimensionTests, InvalidArguments) {
   uno_int value{-1};
   EXPECT_EQ(uno_get_model_number_variables(nullptr, &value), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_model_number_constraints(nullptr, &value), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(value, -1);
   uno_model* model = create_one_variable_model();
   EXPECT_EQ(uno_get_model_number_variables(model, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_model_number_constraints(model, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   uno_destroy_model(model);
}

TEST_F(CAPIResultSizeTests, ExactSizeIsAccepted) {
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   check_vector_getters(this->solver, 2, 2, UNO_STATUS_SUCCESS);
   uno_destroy_model(model);
}

TEST_F(CAPIResultSizeTests, LargerArrayIsRejectedAndUntouched) {
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   check_vector_getters(this->solver, 3, 3, UNO_STATUS_INVALID_ARGUMENT);
   uno_destroy_model(model);
}

TEST_F(CAPIResultSizeTests, SmallerArrayIsRejectedAndUntouched) {
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   check_vector_getters(this->solver, 1, 1, UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_primal_solution(this->solver, -1, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   uno_destroy_model(model);
}

// a solver reused for a smaller model: the sizes of the previous model are rejected (no write past the arrays of the
// new dimensions)
TEST_F(CAPIResultSizeTests, SolverReusedForAnotherModel) {
   uno_model* large_model = create_hs015_model();
   ASSERT_EQ(uno_optimize(this->solver, large_model), UNO_STATUS_SUCCESS);
   uno_model* small_model = create_one_variable_model();
   ASSERT_EQ(uno_optimize(this->solver, small_model), UNO_STATUS_SUCCESS);
   check_vector_getters(this->solver, 2, 2, UNO_STATUS_INVALID_ARGUMENT);
   check_vector_getters(this->solver, 1, 0, UNO_STATUS_SUCCESS);
   // no constraints: a null array of size 0 is accepted
   EXPECT_EQ(uno_get_constraint_dual_solution(this->solver, 0, nullptr), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_solution_constraints(this->solver, 0, nullptr), UNO_STATUS_SUCCESS);
   double x{0.};
   ASSERT_EQ(uno_get_primal_solution(this->solver, 1, &x), UNO_STATUS_SUCCESS);
   EXPECT_NEAR(x, 3., 1e-6);
   uno_destroy_model(small_model);
   uno_destroy_model(large_model);
}
