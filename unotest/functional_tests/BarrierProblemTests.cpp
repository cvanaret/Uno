// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// residuals and local models of the primal-dual barrier problem (PrimalDualInteriorPointProblem)

#include <cmath>
#include <limits>
#include <memory>
#include <tuple>
#include <gtest/gtest.h>
#include "BoundActiveModel.hpp"
#include "ingredients/globalization_strategies/PredictedReductionModels.hpp"
#include "ingredients/hessian_models/ExactHessian.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/InteriorPointParameters.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/barrier_problems/PrimalDualInteriorPointProblem.hpp"
#include "ingredients/subproblem/NewtonSystem.hpp"
#include "linear_algebra/Norm.hpp"
#include "optimization/Direction.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "tools/Statistics.hpp"

using namespace uno;
using uno::test::BoundActiveModel;

namespace {
   // PDIPM over min (x0 + 1)^2 + (x1 - 2)^2  s.t.  x0 + x1 >= 1,  x0 >= 0,  -1 <= x1 <= 1, with variables (x0, x1, s0)
   struct BarrierScenario {
      const BoundActiveModel model{};
      const OptimizationProblem problem{model, 100.};
      const InteriorPointParameters parameters{0.99, 1e10, 0.25, 1e-2, 1e-2, 1e-5, 1.,
         std::pow(std::numeric_limits<double>::epsilon(), 0.75)};
      double barrier_parameter{0.1};
      PrimalDualInteriorPointProblem barrier_problem{problem, parameters, barrier_parameter, 100.};

      [[nodiscard]] Iterate make_iterate(double x0, double x1, double s0) const {
         Iterate iterate(this->barrier_problem.number_variables, this->barrier_problem.number_constraints);
         iterate.primals[0] = x0;
         iterate.primals[1] = x1;
         iterate.primals[2] = s0;
         return iterate;
      }
   };
} // namespace

// c(x) = x0 + x1 = 1 satisfies the constraint c(x) >= 1, but the slack s0 = 3 lags behind: the point is not primal
// feasible for the slacked problem and its reformulation infeasibility (restoration switching test) must not vanish
TEST(BarrierProblem, ReformulationInfeasibilityIncludesSlackResiduals) {
   BarrierScenario scenario;
   const Iterate iterate = scenario.make_iterate(0.5, 0.5, 3.);
   Evaluations evaluations(scenario.model);
   EXPECT_EQ(scenario.problem.primal_infeasibility(iterate, evaluations, Norm::INF), 0.);
   EXPECT_DOUBLE_EQ(scenario.barrier_problem.reformulation_infeasibility(iterate, evaluations, Norm::INF), 2.);
}

// same point: the termination tests use the constraint violation of the unslacked problem (IPOPT)
TEST(BarrierProblem, PrimalInfeasibilityIgnoresSlackResiduals) {
   BarrierScenario scenario;
   const Iterate iterate = scenario.make_iterate(0.5, 0.5, 3.);
   Evaluations evaluations(scenario.model);
   EXPECT_EQ(scenario.barrier_problem.primal_infeasibility(iterate, evaluations, Norm::INF), 0.);
}

// consistent slack: both measures are the constraint violation of the original problem
TEST(BarrierProblem, PrimalInfeasibilityWithConsistentSlack) {
   BarrierScenario scenario;
   const Iterate iterate = scenario.make_iterate(0.25, 0.25, 0.5); // c(x) = 0.5 < 1
   Evaluations evaluations(scenario.model);
   EXPECT_DOUBLE_EQ(scenario.barrier_problem.primal_infeasibility(iterate, evaluations, Norm::INF), 0.5);
   EXPECT_DOUBLE_EQ(scenario.barrier_problem.reformulation_infeasibility(iterate, evaluations, Norm::INF), 0.5);
}

// the predicted infeasibility reduction built at the current iterate must not change when the progress measures of a
// trial iterate are evaluated (the backtracking line search queries the model after evaluating trial iterates)
TEST(BarrierProblem, PredictedInfeasibilityReductionIsNotOverwritten) {
   BarrierScenario scenario;
   const Iterate current_iterate = scenario.make_iterate(0.5, 0.5, 3.);
   Evaluations current_evaluations(scenario.model);
   current_evaluations.evaluate_jacobian(scenario.model, current_iterate.primals);
   const Vector<double> direction{0.1, 0.2, -1.};
   const PredictedInfeasibilityReduction infeasibility_pred = scenario.barrier_problem.build_predicted_infeasibility_reduction(
      current_iterate, direction, Norm::L1, current_evaluations);
   const double reduction = infeasibility_pred(0.5);

   Iterate trial_iterate = scenario.make_iterate(10., -0.5, 1.5);
   Evaluations trial_evaluations(scenario.model);
   scenario.barrier_problem.set_infeasibility_measure(trial_iterate, trial_evaluations, Norm::L1);
   EXPECT_DOUBLE_EQ(infeasibility_pred(0.5), reduction);
   // c - s = -2 and J d = 0.1 + 0.2 + 1 (slack column -1): |-2 + 0.5 * 1.3| = 1.35
   EXPECT_DOUBLE_EQ(reduction, 2. - 1.35);
}

// the bound duals are recovered from the primal direction: dz = μ/s - z - (z/s) dx, which overflows when z/s is huge. The
// direction is then an error, which the line search handles (it used to be an exception, which stopped the solve)
TEST(BarrierProblem, NonFiniteBoundDualDirectionIsASolverError) {
   BarrierScenario scenario;
   ExactHessian hessian_model(scenario.model);
   const std::unique_ptr<NewtonSystem> newton_system = scenario.barrier_problem.create_newton_system(hessian_model, true);
   Iterate iterate = scenario.make_iterate(0.5, 0.5, 3.);
   Evaluations evaluations(scenario.model);
   Statistics statistics{};
   Vector<double> matrix_values(newton_system->number_nonzeros());
   Vector<double> rhs(newton_system->dimension());
   Vector<double> solution(newton_system->dimension());
   solution.fill(0.);
   Direction direction(scenario.barrier_problem.number_variables, scenario.barrier_problem.number_constraints);

   // variable x0 >= 0: s = 0.5
   for (const auto& [multiplier, primal_direction, status]: {
         std::tuple{1., 1e3, SubproblemStatus::OPTIMAL}, std::tuple{1e300, 1e10, SubproblemStatus::ERROR}}) {
      iterate.multipliers.lower_bounds[0] = multiplier;
      solution[0] = primal_direction;
      newton_system->evaluate({statistics, iterate, evaluations}, matrix_values.view());
      newton_system->assemble_rhs({statistics, iterate, evaluations}, rhs.view());
      direction.reset();
      ASSERT_NO_THROW(scenario.barrier_problem.assemble_primal_dual_direction(iterate, *newton_system, solution, direction));
      EXPECT_EQ(direction.status, status) << "multiplier " << multiplier;
   }
}

// same overflow when the bound duals are updated at the end of the feasibility restoration: they are kept
TEST(BarrierProblem, NonFiniteBoundDualDirectionIsDiscarded) {
   BarrierScenario scenario;
   const size_t number_variables = scenario.barrier_problem.number_variables;
   Iterate iterate = scenario.make_iterate(0.5, 0.5, 3.);
   iterate.multipliers.lower_bounds[0] = 1e300;
   iterate.multipliers.lower_bounds[2] = 1.;
   const Vector<double> primal_direction{1e10, 0., 1.};
   Multipliers direction_multipliers(number_variables, 0);
   double step_length = 0.;
   ASSERT_NO_THROW(scenario.barrier_problem.compute_bound_dual_direction(iterate.primals, iterate.multipliers, primal_direction,
      direction_multipliers, step_length));
   EXPECT_EQ(step_length, 1.);
   for (size_t variable_index = 0; variable_index < number_variables; ++variable_index) {
      EXPECT_EQ(direction_multipliers.lower_bounds[variable_index], 0.);
      EXPECT_EQ(direction_multipliers.upper_bounds[variable_index], 0.);
   }
}
