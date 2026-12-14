// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The time limit is honored inside an iteration: the retry loops (trust-region and line-search retries after rejected
// trial points) check it, so that a long iteration (here, slow evaluations that fail at every trial point) does not
// overrun the time limit until its retries are exhausted

#include <chrono>
#include <string>
#include <thread>
#include <gtest/gtest.h>
#include "../SparseTestModel.hpp"
#include "Uno.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Result.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   constexpr auto evaluation_time = std::chrono::milliseconds(40);

   // min (x - 1)^2, -10 <= x <= 10, from x = 0: every evaluation takes 40 ms, and the objective cannot be evaluated
   // anywhere but at the initial point, so that every trial point is rejected
   SparseTestProblem slow_failing_problem() {
      SparseTestProblem problem;
      problem.name = "slow_failing";
      problem.number_variables = 1;
      problem.number_constraints = 0;
      problem.objective = [](const Vector<double>& x) {
         std::this_thread::sleep_for(evaluation_time);
         if (x[0] != 0.) {
            throw FunctionEvaluationError();
         }
         return (x[0] - 1.)*(x[0] - 1.);
      };
      problem.gradient = [](const Vector<double>& x, Vector<double>& g) { g[0] = 2.*(x[0] - 1.); };
      problem.constraints = [](const Vector<double>&, Vector<double>&) {};
      problem.jacobian = [](const Vector<double>&, double*) {};
      problem.hessian_rows = {0};
      problem.hessian_columns = {0};
      problem.hessian = [](const Vector<double>&, double rho, const Vector<double>&, double* H) { H[0] = 2.*rho; };
      problem.variables_lower_bounds = {-10.};
      problem.variables_upper_bounds = {10.};
      problem.initial_point = {0.};
      return problem;
   }

   bool is_preset_available(const std::string& preset) {
      if (preset == "filtersqp") {
         for (const char* solver: QPSolverFactory::available_solvers) {
            if (std::string(solver) == "BQPD") {
               return true;
            }
         }
         return false;
      }
      return !SymmetricIndefiniteLinearSolverFactory::available_solvers().empty();
   }

   class InnerLoopTimeLimit: public ::testing::TestWithParam<std::string> {
   protected:
      void SetUp() override {
         if (!is_preset_available(this->GetParam())) {
            GTEST_SKIP() << "preset not available";
         }
      }
   };
} // namespace

TEST_P(InnerLoopTimeLimit, RetriesStopAtTheTimeLimit) {
   const SparseTestModel model(slow_failing_problem());
   Options options;
   DefaultOptions::load(options);
   Presets::set(options, this->GetParam());
   options.set_double("time_limit", 0.2);
   Logger::set_level(SILENT);
   Uno uno;
   const auto start = std::chrono::steady_clock::now();
   const Result result = uno.solve(model, options);
   const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

   EXPECT_EQ(result.optimization_status, OptimizationStatus::TIME_LIMIT);
   // the time limit plus a few evaluations (the retries until the minimum trust-region radius or step length take
   // seconds)
   EXPECT_LT(elapsed, 0.2 + 6*0.04) << "elapsed time " << elapsed << " s";
   // the last accepted iterate (the initial point) is returned
   ASSERT_EQ(result.primal_solution.size(), size_t{1});
   EXPECT_EQ(result.primal_solution[0], 0.);
}

INSTANTIATE_TEST_SUITE_P(, InnerLoopTimeLimit, ::testing::Values("filtersqp", "ipopt"));
