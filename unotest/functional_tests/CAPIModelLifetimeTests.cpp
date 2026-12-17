// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Tests of the lifetime of the models and solvers of the C API: the optimization works on a copy of the model, so that
// the model may be modified or destroyed during its optimization (e.g. from a callback), and a solver destroyed during
// its own optimization is destroyed when uno_optimize returns

#include <gtest/gtest.h>
#include <vector>
#include "CAPITestProblem.hpp"

using namespace uno;
using namespace uno::capi_test;

namespace {
   // the model modified (or destroyed) by the callbacks, and the solver destroyed by the callbacks
   struct LifetimeTestData {
      uno_model* model{nullptr};
      uno_solver* solver{nullptr};
      bool modified{false};
   };

   class CAPIModelLifetimeTests: public ::testing::Test {
   protected:
      void SetUp() override {
         if (available_preset() == nullptr) {
            GTEST_SKIP() << "no subproblem solver available";
         }
      }
   };

   // the constraints of hs015, extended to the number of constraints passed by Uno (a model that grew during the
   // optimization would make this callback write beyond the buffer of the optimization in progress)
   uno_int growing_constraints(uno_int number_variables, uno_int number_constraints, const double* x, double* constraint_values,
      uno_evaluation_context* context, void* user_data);

   uno_int growing_jacobian(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int number_jacobian_nonzeros,
         const double* x, double* jacobian_values, uno_evaluation_context* /*context*/, void* /*user_data*/) {
      for (uno_int nonzero_index = 0; nonzero_index < number_jacobian_nonzeros; ++nonzero_index) {
         jacobian_values[nonzero_index] = 0.;
      }
      jacobian_values[0] = x[1];
      jacobian_values[1] = 1.;
      jacobian_values[2] = x[0];
      jacobian_values[3] = 2.*x[1];
      return 0;
   }

   // replaces the constraints of the model with 50 constraints and 100 Jacobian nonzeros
   void grow_model(uno_model* model) {
      constexpr uno_int number_constraints = 50;
      std::vector<uno_int> rows(2*number_constraints), columns(2*number_constraints);
      for (uno_int nonzero_index = 0; nonzero_index < 2*number_constraints; ++nonzero_index) {
         rows[static_cast<size_t>(nonzero_index)] = nonzero_index % number_constraints;
         columns[static_cast<size_t>(nonzero_index)] = nonzero_index / number_constraints;
      }
      // the first four nonzeros are those of hs015
      rows[0] = 0; columns[0] = 0; rows[1] = 1; columns[1] = 0; rows[2] = 0; columns[2] = 1; rows[3] = 1; columns[3] = 1;
      ASSERT_EQ(uno_set_constraints(model, number_constraints, growing_constraints, nullptr, nullptr, 2*number_constraints,
         rows.data(), columns.data(), growing_jacobian), UNO_STATUS_SUCCESS);
   }

   uno_int growing_constraints(uno_int /*number_variables*/, uno_int number_constraints, const double* x,
         double* constraint_values, uno_evaluation_context* /*context*/, void* user_data) {
      for (uno_int constraint_index = 0; constraint_index < number_constraints; ++constraint_index) {
         constraint_values[constraint_index] = 0.;
      }
      constraint_values[0] = x[0]*x[1];
      constraint_values[1] = x[0] + x[1]*x[1];
      auto& data = *static_cast<LifetimeTestData*>(user_data);
      if (!data.modified) {
         data.modified = true;
         grow_model(data.model);
      }
      return 0;
   }

   uno_int destroying_constraints(uno_int number_variables, uno_int number_constraints, const double* x, double* constraint_values,
         uno_evaluation_context* context, void* user_data) {
      auto& data = *static_cast<LifetimeTestData*>(user_data);
      if (!data.modified) {
         data.modified = true;
         uno_destroy_model(data.model);
         data.model = nullptr;
      }
      return constraint_functions(number_variables, number_constraints, x, constraint_values, nullptr, context);
   }

   void destroy_solver(const uno_iterate* /*iterate*/, void* user_data) {
      auto& data = *static_cast<LifetimeTestData*>(user_data);
      if (!data.modified) {
         data.modified = true;
         uno_destroy_solver(data.solver);
      }
   }

   // optimizes the model with a new solver: returns the status of uno_optimize and writes the optimization status
   uno_int optimize(uno_model* model, uno_int& optimization_status) {
      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      uno_set_solver_preset(solver, available_preset());
      const uno_int status = uno_optimize(solver, model);
      uno_get_optimization_status(solver, &optimization_status);
      uno_destroy_solver(solver);
      return status;
   }
} // namespace

// the constraints of the model are replaced (more constraints and Jacobian nonzeros) by a callback: the optimization in
// progress is not affected, and the next one solves the modified model
TEST_F(CAPIModelLifetimeTests, ModelModifiedDuringItsOptimization) {
   uno_model* model = create_hs015_model();
   ASSERT_NE(model, nullptr);
   LifetimeTestData data{model, nullptr, false};
   uno_int jacobian_rows[] = {0, 1, 0, 1};
   uno_int jacobian_columns[] = {0, 0, 1, 1};
   double constraints_lower_bounds[] = {1., 0.};
   ASSERT_EQ(uno_set_constraints(model, number_constraints, growing_constraints, constraints_lower_bounds, nullptr, 4,
      jacobian_rows, jacobian_columns, growing_jacobian), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_user_data(model, &data), UNO_STATUS_SUCCESS);

   uno_int optimization_status{-1};
   ASSERT_EQ(optimize(model, optimization_status), UNO_STATUS_SUCCESS);
   EXPECT_TRUE(data.modified);
   EXPECT_EQ(optimization_status, UNO_OPTIMIZATION_SUCCESS);

   // the next optimization solves the model with 50 constraints
   uno_solver* solver = new_solver();
   uno_set_solver_string_option(solver, "logger", "SILENT");
   uno_set_solver_preset(solver, available_preset());
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   std::vector<double> constraint_values(50);
   EXPECT_EQ(uno_get_solution_constraints(solver, 50, constraint_values.data()), UNO_STATUS_SUCCESS);
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

// the model is destroyed by a callback: the optimization in progress carries on with its copy of the model
TEST_F(CAPIModelLifetimeTests, ModelDestroyedDuringItsOptimization) {
   uno_model* model = create_hs015_model();
   ASSERT_NE(model, nullptr);
   LifetimeTestData data{model, nullptr, false};
   uno_int jacobian_rows[] = {0, 1, 0, 1};
   uno_int jacobian_columns[] = {0, 0, 1, 1};
   double constraints_lower_bounds[] = {1., 0.};
   ASSERT_EQ(uno_set_constraints(model, number_constraints, destroying_constraints, constraints_lower_bounds, nullptr, 4,
      jacobian_rows, jacobian_columns, jacobian), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_user_data(model, &data), UNO_STATUS_SUCCESS);

   uno_int optimization_status{-1};
   ASSERT_EQ(optimize(model, optimization_status), UNO_STATUS_SUCCESS);
   EXPECT_TRUE(data.modified);
   EXPECT_EQ(data.model, nullptr);
   EXPECT_EQ(optimization_status, UNO_OPTIMIZATION_SUCCESS);
}

// the solver is destroyed by one of its callbacks: the optimization carries on, and the solver is destroyed when
// uno_optimize returns (checked by the sanitizers: no use after free, no leak)
TEST_F(CAPIModelLifetimeTests, SolverDestroyedDuringItsOptimization) {
   uno_model* model = create_hs015_model();
   ASSERT_NE(model, nullptr);
   uno_solver* solver = new_solver();
   LifetimeTestData data{model, solver, false};
   uno_set_solver_string_option(solver, "logger", "SILENT");
   uno_set_solver_preset(solver, available_preset());
   ASSERT_EQ(uno_set_solver_callbacks(solver, destroy_solver, nullptr, &data), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   EXPECT_TRUE(data.modified);
   // the solver no longer exists
   uno_destroy_model(model);
}
