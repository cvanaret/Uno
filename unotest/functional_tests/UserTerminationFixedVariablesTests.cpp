// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// After a user termination request, the user functions are not called again: the last accepted iterate is returned,
// also when the preprocessing eliminated fixed variables (whose bound multipliers are recovered from the Lagrangian
// gradient when the user functions may still be called)

#include <cmath>
#include <memory>
#include <gtest/gtest.h>
#include "../SparseTestModel.hpp"
#include "Uno.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "optimization/Result.hpp"
#include "optimization/UserTermination.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   struct GradientCalls {
      bool stop_requested{false};
      size_t calls_after_stop{0};
   };

   // x = 3 (fixed), -4 <= z <= 2: min x + (z - 1)^2 / 8. The gradient requests the termination once z > 0.251, and
   // at every call after that
   SparseTestProblem fixed_variable_problem(const std::shared_ptr<GradientCalls>& calls) {
      SparseTestProblem problem;
      problem.name = "fixed_variable_termination";
      problem.number_variables = 2;
      problem.number_constraints = 0;
      problem.objective = [](const Vector<double>& x) { return x[0] + (x[1] - 1.)*(x[1] - 1.)/8.; };
      problem.gradient = [calls](const Vector<double>& x, Vector<double>& g) {
         if (calls->stop_requested) {
            ++calls->calls_after_stop;
            throw UserTermination();
         }
         if (0.251 < x[1]) {
            calls->stop_requested = true;
            throw UserTermination();
         }
         g[0] = 1.;
         g[1] = (x[1] - 1.)/4.;
      };
      problem.constraints = [](const Vector<double>&, Vector<double>&) {};
      problem.jacobian = [](const Vector<double>&, double*) {};
      problem.hessian_rows = {1};
      problem.hessian_columns = {1};
      problem.hessian = [](const Vector<double>&, double rho, const Vector<double>&, double* H) { H[0] = rho/4.; };
      problem.variables_lower_bounds = {3., -4.};
      problem.variables_upper_bounds = {3., 2.};
      problem.initial_point = {3., 0.};
      return problem;
   }

   bool is_bqpd_available() {
      for (const char* solver: QPSolverFactory::available_solvers) {
         if (std::string(solver) == "BQPD") {
            return true;
         }
      }
      return false;
   }
} // namespace

TEST(UserTerminationFixedVariables, LastAcceptedIterateIsReturned) {
   if (!is_bqpd_available()) {
      GTEST_SKIP() << "BQPD not available";
   }
   auto calls = std::make_shared<GradientCalls>();
   const SparseTestModel model(fixed_variable_problem(calls));
   Options options;
   DefaultOptions::load(options);
   Presets::set(options, "filtersqp");
   options.set_string("hessian_model", "identity");
   Logger::set_level(SILENT);
   Uno uno;
   const Result result = uno.solve(model, options);

   ASSERT_TRUE(calls->stop_requested);
   EXPECT_EQ(result.optimization_status, OptimizationStatus::USER_TERMINATION);
   // no user function call after the termination request
   EXPECT_EQ(calls->calls_after_stop, size_t{0});
   // the accepted iterate (3, 0.25), in the space of the original model (the fixed variable at its value)
   ASSERT_EQ(result.primal_solution.size(), size_t{2});
   EXPECT_EQ(result.primal_solution[0], 3.);
   EXPECT_NEAR(result.primal_solution[1], 0.25, 1e-12);
   EXPECT_EQ(result.number_iterations, size_t{2});
   // the objective of the accepted iterate is known
   EXPECT_NEAR(result.solution_objective, 3. + 0.75*0.75/8., 1e-12);
   // the bound multipliers of the fixed variable cannot be recovered without the gradient: they are unavailable
   EXPECT_TRUE(std::isnan(result.lower_bound_dual_solution[0]));
   EXPECT_TRUE(std::isnan(result.upper_bound_dual_solution[0]));
}
