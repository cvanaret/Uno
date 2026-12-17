// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "ingredients/constraint_relaxation_strategies/relaxed_problems/l1RelaxedProblem.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/Multipliers.hpp"
#include "linear_algebra/Norm.hpp"
#include "tools/Infinity.hpp"

using namespace uno;

// Bug: the predicted reduction of the objective of the l1 feasibility problem (sum of the elastic variables) ignored the
// curvature term -1/2 d^T H d, whereas the restoration QP minimizes rho sum(p + n) + 1/2 d^T H d, with H the Hessian of
// the Lagrangian of the feasibility problem (sum of multipliers times constraint Hessians, generally indefinite). The
// switching condition and the Armijo test (FLT: Delta q = q(0) - q(d)) were then applied to the decrease of a different
// model: a nonconvex restoration QP step with a positive Delta q could be classified as h-type (linear part <= 0).
TEST(l1RelaxedProblemPredictedReduction, IncludesCurvature) {
   // x0^2 + x1 <= 1 (one elastic variable p: x0^2 + x1 - p <= 1)
   const DenseTestModel model("feasibility", 2, 1, ProblemType::NONLINEAR,
      [](const Vector<double>&) { return 0.; },
      [](const Vector<double>&, Vector<double>& g) { g[0] = 0.; g[1] = 0.; },
      [](const Vector<double>& x, Vector<double>& c) { c[0] = x[0]*x[0] + x[1]; },
      [](const Vector<double>& x, double* J) { J[0] = 2.*x[0]; J[1] = 1.; },
      [](const Vector<double>&, double, const Vector<double>& y, double* H) { H[0] = -2.*y[0]; H[1] = 0.; H[2] = 0.; },
      {-10., -10.}, {10., 10.}, {-Inf}, {1.}, {1., 1.});
   const double coefficient = 2.;
   const l1RelaxedProblem problem(model, 0., coefficient, true, false, 100.);
   ASSERT_EQ(problem.number_variables, 3);

   const Iterate iterate(problem.number_variables, problem.number_constraints);
   Evaluations evaluations(model);
   // the elastic variable decreases by 0.5
   const Vector<double> direction{0.1, -0.2, -0.5};
   const double hessian_quadratic_form = 3.;
   const auto predicted_objective_reduction = problem.build_predicted_objective_reduction(iterate, direction,
      evaluations, hessian_quadratic_form);
   const double linear_reduction = coefficient*0.5;
   for (const double step_length: {1., 0.5}) {
      EXPECT_DOUBLE_EQ(predicted_objective_reduction(step_length, 0., false), step_length*linear_reduction);
      EXPECT_DOUBLE_EQ(predicted_objective_reduction(step_length, 0., true),
         step_length*linear_reduction - step_length*step_length/2.*hessian_quadratic_form);
   }
}

// review item: the infeasible-stationarity test must check the complementarity of the violated equality constraints, whose
// multipliers are ±ρ at an infeasible stationary point of the l1 constraint violation. A violated equality constraint
// with a multiplier different from ±ρ has a nonzero complementarity error
TEST(l1RelaxedProblemComplementarity, ViolatedEqualityConstraintsRequireMultipliersAtRho) {
   // x0 + x1 = 1 (equality), x0 - x1 <= 0 (inequality)
   const DenseTestModel model("equality", 2, 2, ProblemType::NONLINEAR,
      [](const Vector<double>&) { return 0.; },
      [](const Vector<double>&, Vector<double>& g) { g[0] = 0.; g[1] = 0.; },
      [](const Vector<double>& x, Vector<double>& c) { c[0] = x[0] + x[1]; c[1] = x[0] - x[1]; },
      [](const Vector<double>&, double* J) { J[0] = 1.; J[1] = 1.; J[2] = 1.; J[3] = -1.; },
      [](const Vector<double>&, double, const Vector<double>&, double* H) { H[0] = H[1] = H[2] = 0.; },
      {-Inf, -Inf}, {Inf, Inf}, {1., -Inf}, {1., 0.}, {0., 0.});
   const double rho = 2.;
   const l1RelaxedProblem problem(model, 0., rho, true, false, 100.);
   const Vector<double> primals(problem.number_variables);
   Multipliers multipliers(problem.number_variables, model.number_constraints);
   const auto error = [&](double constraint_value, double multiplier) {
      const Vector<double> constraints{constraint_value, -1.}; // the inequality is satisfied
      multipliers.constraints[0] = multiplier;
      multipliers.constraints[1] = 0.;
      return problem.complementarity_error(primals, constraints, multipliers, Norm::INF);
   };
   // violated from above (c = 3 > 1): the multiplier must be -ρ
   EXPECT_DOUBLE_EQ(error(3., -rho), 0.);
   EXPECT_GT(error(3., 0.), 0.);
   EXPECT_GT(error(3., rho), 0.);
   // violated from below (c = -1 < 1): the multiplier must be +ρ
   EXPECT_DOUBLE_EQ(error(-1., rho), 0.);
   EXPECT_GT(error(-1., -rho), 0.);
   // satisfied: no complementarity condition on the multiplier of an equality constraint
   EXPECT_DOUBLE_EQ(error(1., 0.5), 0.);
}
