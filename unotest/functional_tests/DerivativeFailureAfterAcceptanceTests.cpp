// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// A trial iterate accepted by the globalization strategy is rejected if the derivatives cannot be evaluated there (the
// next subproblem could not be formed), or, in the restoration phase, if the functions of the original problem cannot be
// evaluated there (test of the switch back to the optimality phase). The globalization strategy (filter, funnel), the
// Hessian model and the bounds of interior-point methods must then be left untouched: they are updated only once the
// trial iterate is definitely accepted (see DeferredGlobalizationUpdateTests). These tests run the whole solver

#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "Uno.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Result.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   // min (x0 - 1)^2 + (x1 - 2)^2 s.t. x0^2 + x1^2 = 1 from (2, 2). Optimum (1, 2)/sqrt(5), objective 6 - 2 sqrt(5).
   // The objective gradient cannot be evaluated at the first point (other than the initial point) where it is requested
   class GradientFailsOnceModel: public DenseTestModel {
   public:
      explicit GradientFailsOnceModel(std::shared_ptr<size_t> number_failures):
         DenseTestModel("gradient_fails_once", 2, 1, ProblemType::NONLINEAR,
            [](const Vector<double>& x) { return (x[0] - 1.)*(x[0] - 1.) + (x[1] - 2.)*(x[1] - 2.); },
            [number_failures](const Vector<double>& x, Vector<double>& g) {
               if (*number_failures == 0 && !(x[0] == 2. && x[1] == 2.)) {
                  ++*number_failures;
                  throw GradientEvaluationError();
               }
               g[0] = 2.*(x[0] - 1.); g[1] = 2.*(x[1] - 2.);
            },
            [](const Vector<double>& x, Vector<double>& c) { c[0] = x[0]*x[0] + x[1]*x[1]; },
            [](const Vector<double>& x, double* J) { J[0] = 2.*x[0]; J[1] = 2.*x[1]; },
            [](const Vector<double>&, double rho, const Vector<double>& y, double* H) {
               H[0] = 2.*rho - 2.*y[0]; H[1] = 0.; H[2] = 2.*rho - 2.*y[0];
            },
            {-Inf, -Inf}, {Inf, Inf}, {1.}, {1.}, {2., 2.}) { }
   };

   void solve_with_preset(const std::string& preset) {
      auto number_failures = std::make_shared<size_t>(0);
      const GradientFailsOnceModel model(number_failures);
      Options options;
      DefaultOptions::load(options);
      Presets::set(options, preset);
      Logger::set_level(SILENT);
      Uno uno;
      const Result result = uno.solve(model, options);
      // the gradient evaluation did fail at a trial iterate, which was rejected
      EXPECT_EQ(*number_failures, 1u);
      ASSERT_EQ(result.optimization_status, OptimizationStatus::SUCCESS);
      EXPECT_NEAR(result.solution_objective, 6. - 2.*std::sqrt(5.), 1e-6);
   }
} // namespace

TEST(DerivativeFailureAfterAcceptance, LineSearchFilterInteriorPoint) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "the interior-point method requires a linear solver";
   }
   solve_with_preset("ipopt");
}

// min x0 + x1 s.t. x0^2 + x1^2 + 1 = 0, x0^3 - x1 = 0 from (3, -2) (SecondLevelRestorationTests): infeasible, the
// expected outcome is an infeasible stationary point. The objective cannot be evaluated at its 507th evaluation, which
// (with the ipopt preset) is that of the first trial iterate of the restoration phase, accepted by the restoration
// filter. In the restoration phase, the objective is evaluated only by the test of the switch back to the optimality
// phase: the trial iterate is rejected after its acceptance by the strategy. If the algorithm changes, the failure may
// fall elsewhere: the test then still checks the robustness of the solver to a failed evaluation
TEST(DerivativeFailureAfterAcceptance, ObjectiveFailureInSwitchBackTest) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "the interior-point method requires a linear solver";
   }
   constexpr size_t failing_evaluation = 507;
   auto number_evaluations = std::make_shared<size_t>(0);
   const DenseTestModel model("infeasible_circle_objective_fails_once", 2, 2, ProblemType::NONLINEAR,
      [number_evaluations](const Vector<double>& x) {
         ++*number_evaluations;
         return (*number_evaluations == failing_evaluation) ? std::nan("") : x[0] + x[1];
      },
      [](const Vector<double>&, Vector<double>& g) { g[0] = 1.; g[1] = 1.; },
      [](const Vector<double>& x, Vector<double>& c) { c[0] = x[0]*x[0] + x[1]*x[1] + 1.; c[1] = x[0]*x[0]*x[0] - x[1]; },
      [](const Vector<double>& x, double* J) { J[0] = 2.*x[0]; J[1] = 2.*x[1]; J[2] = 3.*x[0]*x[0]; J[3] = -1.; },
      [](const Vector<double>& x, double, const Vector<double>& y, double* H) {
         H[0] = -2.*y[0] - 6.*y[1]*x[0]; H[1] = 0.; H[2] = -2.*y[0];
      },
      {-Inf, -Inf}, {Inf, Inf}, {0., 0.}, {0., 0.}, {3., -2.});
   Options options;
   DefaultOptions::load(options);
   Presets::set(options, "ipopt");
   options.set_integer("max_iterations", 500);
   Logger::set_level(SILENT);
   Uno uno;
   const Result result = uno.solve(model, options);
   ASSERT_GE(*number_evaluations, failing_evaluation);
   EXPECT_EQ(result.optimization_status, OptimizationStatus::SUCCESS);
   EXPECT_EQ(result.solution_status, SolutionStatus::INFEASIBLE_STATIONARY_POINT);
}

#ifdef HAS_BQPD
TEST(DerivativeFailureAfterAcceptance, TrustRegionFilterSQP) {
   solve_with_preset("filtersqp");
}

TEST(DerivativeFailureAfterAcceptance, TrustRegionFunnelSQP) {
   solve_with_preset("funnelsqp");
}
#endif
