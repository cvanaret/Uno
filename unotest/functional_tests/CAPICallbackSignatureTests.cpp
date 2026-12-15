// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Signatures of the evaluation callbacks of the C API and evaluation contexts:
// - the callbacks that depend on the constraints all receive number_variables and number_constraints first;
// - every callback receives the evaluation context of the evaluated point right before "user_data". A workspace can be
// attached to a context: Uno evaluates the current and trial points in different contexts, so that the evaluation of a
// trial point does not overwrite the workspace of the current point, and destroys the contexts before uno_optimize
// returns. A context is not bound to a point: the callbacks check whether x is new.

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <type_traits>
#include <vector>
#include "CAPITestProblem.hpp"

using namespace uno;
using namespace uno::capi_test;

// (n, x, f, context, user_data)
static_assert(std::is_same_v<uno_objective_callback,
   uno_int (*)(uno_int, const double*, double*, uno_evaluation_context*, void*)>);
// (n, x, gradient, context, user_data)
static_assert(std::is_same_v<uno_objective_gradient_callback,
   uno_int (*)(uno_int, const double*, double*, uno_evaluation_context*, void*)>);
// (n, m, x, c, context, user_data)
static_assert(std::is_same_v<uno_constraints_callback,
   uno_int (*)(uno_int, uno_int, const double*, double*, uno_evaluation_context*, void*)>);
// (n, m, nnz, x, values, context, user_data)
static_assert(std::is_same_v<uno_constraints_jacobian_callback,
   uno_int (*)(uno_int, uno_int, uno_int, const double*, double*, uno_evaluation_context*, void*)>);
// (n, m, nnz, x, rho, y, values, context, user_data)
static_assert(std::is_same_v<uno_lagrangian_hessian_callback,
   uno_int (*)(uno_int, uno_int, uno_int, const double*, double, const double*, double*, uno_evaluation_context*, void*)>);
// (n, m, x, vector, result, context, user_data)
static_assert(std::is_same_v<uno_constraints_jacobian_operator_callback,
   uno_int (*)(uno_int, uno_int, const double*, const double*, double*, uno_evaluation_context*, void*)>);
static_assert(std::is_same_v<uno_constraints_jacobian_transposed_operator_callback,
   uno_int (*)(uno_int, uno_int, const double*, const double*, double*, uno_evaluation_context*, void*)>);
// (n, m, x, rho, y, vector, result, context, user_data)
static_assert(std::is_same_v<uno_lagrangian_hessian_operator_callback,
   uno_int (*)(uno_int, uno_int, const double*, double, const double*, const double*, double*, uno_evaluation_context*, void*)>);
// (workspace, user_data)
static_assert(std::is_same_v<uno_evaluation_workspace_destructor, void (*)(void*, void*)>);

namespace {
   // the workspace of a context: the last point evaluated in the context
   struct Workspace {
      std::vector<double> last_point{};
   };

   // the user data: the workspaces created and destroyed, and the Hessian evaluations at the last point of their context
   struct WorkspaceLog {
      size_t number_evaluations{0};
      size_t number_null_contexts{0};
      std::set<Workspace*> created{};
      std::set<Workspace*> destroyed{};
      size_t number_hessian_evaluations{0};
      size_t number_hessian_evaluations_at_last_point{0};
   };

   WorkspaceLog& log_of(void* user_data) {
      return *static_cast<WorkspaceLog*>(user_data);
   }

   // returns the workspace of the context (created upon the first evaluation in the context)
   Workspace* workspace_of(WorkspaceLog& log, uno_evaluation_context* context) {
      void* workspace = nullptr;
      EXPECT_EQ(uno_evaluation_context_get_workspace(context, &workspace), UNO_STATUS_SUCCESS);
      if (workspace == nullptr) {
         auto* new_workspace = new Workspace;
         log.created.insert(new_workspace);
         EXPECT_EQ(uno_evaluation_context_set_workspace(context, new_workspace), UNO_STATUS_SUCCESS);
         return new_workspace;
      }
      return static_cast<Workspace*>(workspace);
   }

   // records an evaluation at x in the context
   void record(const double* x, uno_evaluation_context* context, void* user_data, bool is_hessian = false) {
      WorkspaceLog& log = log_of(user_data);
      ++log.number_evaluations;
      if (context == nullptr) {
         ++log.number_null_contexts;
         return;
      }
      Workspace* workspace = workspace_of(log, context);
      const std::vector<double> point(x, x + number_variables);
      if (is_hessian) {
         ++log.number_hessian_evaluations;
         if (workspace->last_point == point) {
            ++log.number_hessian_evaluations_at_last_point;
         }
      }
      workspace->last_point = point;
   }

   void destroy_workspace(void* workspace, void* user_data) {
      auto* user_workspace = static_cast<Workspace*>(workspace);
      log_of(user_data).destroyed.insert(user_workspace);
      delete user_workspace;
   }

   uno_int logged_objective(uno_int n, const double* x, double* objective_value, uno_evaluation_context* context, void* user_data) {
      record(x, context, user_data);
      return objective_function(n, x, objective_value, context, user_data);
   }

   uno_int logged_gradient(uno_int n, const double* x, double* gradient, uno_evaluation_context* context, void* user_data) {
      record(x, context, user_data);
      return objective_gradient(n, x, gradient, context, user_data);
   }

   uno_int logged_constraints(uno_int n, uno_int m, const double* x, double* values, uno_evaluation_context* context, void* user_data) {
      record(x, context, user_data);
      return constraint_functions(n, m, x, values, context, user_data);
   }

   uno_int logged_jacobian(uno_int n, uno_int m, uno_int nnz, const double* x, double* values, uno_evaluation_context* context,
         void* user_data) {
      record(x, context, user_data);
      return jacobian(n, m, nnz, x, values, context, user_data);
   }

   uno_int logged_hessian(uno_int n, uno_int m, uno_int nnz, const double* x, double objective_multiplier,
         const double* multipliers, double* values, uno_evaluation_context* context, void* user_data) {
      record(x, context, user_data, /* is_hessian = */ true);
      return lagrangian_hessian(n, m, nnz, x, objective_multiplier, multipliers, values, context, user_data);
   }

   uno_model* create_logged_hs015_model(WorkspaceLog& log) {
      double variables_lower_bounds[] = {-Inf, -Inf};
      double variables_upper_bounds[] = {0.5, Inf};
      double constraints_lower_bounds[] = {1., 0.};
      double constraints_upper_bounds[] = {Inf, Inf};
      uno_int jacobian_row_indices[] = {0, 1, 0, 1};
      uno_int jacobian_column_indices[] = {0, 0, 1, 1};
      uno_int hessian_row_indices[] = {0, 1, 1};
      uno_int hessian_column_indices[] = {0, 0, 1};
      double x0[] = {-2., 1.};
      uno_model* model = new_model(UNO_PROBLEM_NONLINEAR, number_variables, variables_lower_bounds,
         variables_upper_bounds, UNO_ZERO_BASED_INDEXING);
      uno_set_objective(model, UNO_MINIMIZE, logged_objective, logged_gradient);
      uno_set_constraints(model, number_constraints, logged_constraints, constraints_lower_bounds,
         constraints_upper_bounds, 4, jacobian_row_indices, jacobian_column_indices, logged_jacobian);
      uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_row_indices, hessian_column_indices,
         logged_hessian);
      uno_set_initial_primal_iterate(model, x0);
      uno_set_user_data(model, &log);
      return model;
   }

   class CAPIEvaluationContextTests: public ::testing::Test {
   protected:
      void SetUp() override {
         if (available_preset() == nullptr) {
            GTEST_SKIP() << "no subproblem solver available";
         }
         this->solver = new_solver();
         ASSERT_NE(this->solver, nullptr);
         ASSERT_EQ(uno_set_solver_string_option(this->solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
         ASSERT_EQ(uno_set_solver_preset(this->solver, available_preset()), UNO_STATUS_SUCCESS);
      }

      void TearDown() override {
         uno_destroy_solver(this->solver);
      }

      uno_solver* solver{nullptr};
   };
} // namespace

// the current and trial points are evaluated in different contexts, and the workspaces are destroyed (with the user
// data) before uno_optimize returns
TEST_F(CAPIEvaluationContextTests, WorkspacesAreAttachedToContextsAndDestroyed) {
   WorkspaceLog log;
   uno_model* model = create_logged_hs015_model(log);
   ASSERT_EQ(uno_set_evaluation_workspace_destructor(model, destroy_workspace), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);

   EXPECT_GT(log.number_evaluations, 0u);
   EXPECT_EQ(log.number_null_contexts, 0u);
   // at least the contexts of the current and the trial iterates
   EXPECT_GE(log.created.size(), 2u);
   EXPECT_EQ(log.destroyed, log.created);
   uno_destroy_model(model);
}

// on hs015 with the preset, the Hessian is evaluated at the current iterate in the context in which it was evaluated:
// the point of the previous evaluation in the context is the same, even when trial iterates were evaluated in between (in
// another context). This is the expected behavior here, not a guarantee of the API: the callbacks must still check x
TEST_F(CAPIEvaluationContextTests, HessianIsEvaluatedInTheContextOfItsPoint) {
   WorkspaceLog log;
   uno_model* model = create_logged_hs015_model(log);
   ASSERT_EQ(uno_set_evaluation_workspace_destructor(model, destroy_workspace), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   uno_destroy_model(model);

   if (log.number_hessian_evaluations == 0) {
      GTEST_SKIP() << "the preset does not use the Lagrangian Hessian";
   }
   EXPECT_EQ(log.number_hessian_evaluations_at_last_point, log.number_hessian_evaluations);
}

// each solve has its own contexts: the workspaces of a solve are not seen by the next one
TEST_F(CAPIEvaluationContextTests, EachSolveHasItsOwnContexts) {
   WorkspaceLog log;
   uno_model* model = create_logged_hs015_model(log);
   ASSERT_EQ(uno_set_evaluation_workspace_destructor(model, destroy_workspace), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   const std::set<Workspace*> workspaces_first_solve = log.created;
   ASSERT_EQ(log.destroyed, workspaces_first_solve);
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   uno_destroy_model(model);
   EXPECT_GT(log.created.size(), workspaces_first_solve.size());
   EXPECT_EQ(log.destroyed, log.created);
}

// the ingredients of the solve (e.g. the watchdog iterate of the line search, triggered after each shortened step) do not
// keep contexts after uno_optimize returns
TEST_F(CAPIEvaluationContextTests, WatchdogContextsAreDestroyedBeforeReturn) {
   ASSERT_EQ(uno_set_solver_string_option(this->solver, "globalization_mechanism", "LS"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_integer_option(this->solver, "LS_watchdog_shortened_iterations_trigger", 1), UNO_STATUS_SUCCESS);
   WorkspaceLog log;
   uno_model* model = create_logged_hs015_model(log);
   ASSERT_EQ(uno_set_evaluation_workspace_destructor(model, destroy_workspace), UNO_STATUS_SUCCESS);
   uno_optimize(this->solver, model);
   // checked before the solver and the model are destroyed
   EXPECT_EQ(log.destroyed, log.created);
   uno_destroy_model(model);
}

// without a workspace destructor, Uno does not destroy the workspaces: the user does
TEST_F(CAPIEvaluationContextTests, WorkspacesAreNotDestroyedWithoutDestructor) {
   WorkspaceLog log;
   uno_model* model = create_logged_hs015_model(log);
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   uno_destroy_model(model);
   EXPECT_FALSE(log.created.empty());
   EXPECT_TRUE(log.destroyed.empty());
   for (Workspace* workspace: log.created) {
      delete workspace;
   }
}

TEST(CAPIEvaluationContext, InvalidArguments) {
   void* workspace = nullptr;
   EXPECT_EQ(uno_evaluation_context_get_workspace(nullptr, &workspace), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_evaluation_context_set_workspace(nullptr, workspace), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_evaluation_workspace_destructor(nullptr, destroy_workspace), UNO_STATUS_INVALID_ARGUMENT);
}
