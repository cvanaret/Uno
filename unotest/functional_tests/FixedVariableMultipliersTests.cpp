// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The bound multipliers of the variables fixed by the preprocessing are recovered from the Lagrangian gradient at the
// solution. When they cannot be recovered (derivative evaluation failure, termination request), they are reported as
// unavailable (NaN), and a successful solve becomes an evaluation error: a result must not certify a KKT point whose
// multipliers do not satisfy the stationarity equation of the original model

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <gtest/gtest.h>
#include "../SparseTestModel.hpp"
#include "Uno.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Result.hpp"
#include "optimization/UserTermination.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   enum class GradientFailure { NONE, NAN_VALUE, EXCEPTION };

   // x0 = 3 (fixed); with a free variable: min x0 + (x1 - 1)^2, otherwise min x0. The gradient of the fixed variable
   // (which is only needed to recover its bound multiplier) fails as requested
   SparseTestProblem fixed_variable_problem(GradientFailure failure, bool with_free_variable) {
      SparseTestProblem problem;
      problem.name = "fixed_variable_multipliers";
      problem.number_variables = with_free_variable ? 2 : 1;
      problem.number_constraints = 0;
      problem.objective = [=](const Vector<double>& x) { return x[0] + (with_free_variable ? (x[1] - 1.)*(x[1] - 1.) : 0.); };
      problem.gradient = [=](const Vector<double>& x, Vector<double>& g) {
         if (failure == GradientFailure::EXCEPTION) {
            throw GradientEvaluationError();
         }
         g[0] = (failure == GradientFailure::NAN_VALUE) ? std::numeric_limits<double>::quiet_NaN() : 1.;
         if (with_free_variable) {
            g[1] = 2.*(x[1] - 1.);
         }
      };
      problem.constraints = [](const Vector<double>&, Vector<double>&) {};
      problem.jacobian = [](const Vector<double>&, double*) {};
      if (with_free_variable) {
         problem.hessian_rows = {1};
         problem.hessian_columns = {1};
         problem.hessian = [](const Vector<double>&, double rho, const Vector<double>&, double* H) { H[0] = 2.*rho; };
      }
      else {
         problem.hessian = [](const Vector<double>&, double, const Vector<double>&, double*) {};
      }
      problem.variables_lower_bounds = {3.};
      problem.variables_upper_bounds = {3.};
      problem.initial_point = {3.};
      if (with_free_variable) {
         problem.variables_lower_bounds.push_back(-10.);
         problem.variables_upper_bounds.push_back(10.);
         problem.initial_point.push_back(0.);
      }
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

   Result solve(const Model& model, const std::string& preset) {
      Options options;
      DefaultOptions::load(options);
      Presets::set(options, preset);
      Logger::set_level(SILENT);
      Uno uno;
      return uno.solve(model, options);
   }

   class FixedVariableMultipliers: public ::testing::TestWithParam<std::tuple<std::string, bool>> {
   protected:
      void SetUp() override {
         if (!is_preset_available(std::get<0>(this->GetParam()))) {
            GTEST_SKIP() << "preset not available";
         }
      }
   };
} // namespace

// control: the multipliers of the fixed variable absorb the objective gradient (z_L - z_U = 1)
TEST_P(FixedVariableMultipliers, AreRecovered) {
   const auto& [preset, with_free_variable] = this->GetParam();
   const SparseTestModel model(fixed_variable_problem(GradientFailure::NONE, with_free_variable));
   const Result result = solve(model, preset);
   EXPECT_EQ(result.optimization_status, OptimizationStatus::SUCCESS);
   EXPECT_EQ(result.solution_status, SolutionStatus::FEASIBLE_KKT_POINT);
   EXPECT_NEAR(result.lower_bound_dual_solution[0] - result.upper_bound_dual_solution[0], 1., 1e-8);
}

TEST_P(FixedVariableMultipliers, NonfiniteDerivativeMakesThemUnavailable) {
   const auto& [preset, with_free_variable] = this->GetParam();
   const SparseTestModel model(fixed_variable_problem(GradientFailure::NAN_VALUE, with_free_variable));
   const Result result = solve(model, preset);
   EXPECT_EQ(result.optimization_status, OptimizationStatus::EVALUATION_ERROR);
   EXPECT_EQ(result.primal_solution[0], 3.);
   EXPECT_TRUE(std::isnan(result.lower_bound_dual_solution[0]));
   EXPECT_TRUE(std::isnan(result.upper_bound_dual_solution[0]));
}

TEST_P(FixedVariableMultipliers, ThrowingDerivativeMakesThemUnavailable) {
   const auto& [preset, with_free_variable] = this->GetParam();
   if (with_free_variable) {
      GTEST_SKIP() << "the gradient of the free variable is needed by the iterations";
   }
   const SparseTestModel model(fixed_variable_problem(GradientFailure::EXCEPTION, with_free_variable));
   const Result result = solve(model, preset);
   EXPECT_EQ(result.optimization_status, OptimizationStatus::EVALUATION_ERROR);
   EXPECT_EQ(result.primal_solution[0], 3.);
   EXPECT_TRUE(std::isnan(result.lower_bound_dual_solution[0]));
   EXPECT_TRUE(std::isnan(result.upper_bound_dual_solution[0]));
   // no stationarity is certified without the multipliers
   EXPECT_FALSE(result.solution_stationarity == 0.);
}

INSTANTIATE_TEST_SUITE_P(, FixedVariableMultipliers, ::testing::Combine(
   ::testing::Values("filtersqp", "ipopt"),
   ::testing::Bool()));
