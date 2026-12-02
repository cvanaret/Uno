// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cmath>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/LBFGSHessian.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "tools/Statistics.hpp"

using namespace uno;

namespace {
   // objective (x0² + x1²)/2, constraint x0 x1: the Lagrangian Hessian is [[1, -λ], [-λ, 1]]
   DenseTestModel quadratic_model() {
      return DenseTestModel("reset", 2, 1, ProblemType::NONLINEAR,
         [](const Vector<double>& x) { return (x[0] * x[0] + x[1] * x[1]) / 2.; },
         [](const Vector<double>& x, Vector<double>& gradient) { gradient = x; },
         [](const Vector<double>& x, Vector<double>& constraints) { constraints[0] = x[0] * x[1]; },
         [](const Vector<double>& x, double* jacobian) { jacobian[0] = x[1]; jacobian[1] = x[0]; },
         [](const Vector<double>&, double weight, const Vector<double>& multipliers, double* hessian) {
            hessian[0] = weight; hessian[1] = -multipliers[0]; hessian[2] = weight;
         },
         {0., 0.}, {2., 2.}, {1.}, {1.}, {1., 1.});
   }

   // feed the pair s = (h, h) at x = (1, 1) with the constraint multiplier λ: y = (1 - λ) s, i.e. sᵀy / sᵀs = 1 - λ
   void notify_pair(LBFGSHessian& hessian, Statistics& statistics, const Model& model, double multiplier) {
      const double step = std::ldexp(1., -10);
      Iterate current(2, 1), trial(2, 1);
      current.primals = Vector<double>{1., 1.};
      trial.primals = Vector<double>{1. + step, 1. + step};
      trial.multipliers.constraints[0] = multiplier;
      Evaluations current_evaluations(model), trial_evaluations(model);
      hessian.notify_trial_iterate(statistics, current, trial, current_evaluations, trial_evaluations);
   }

   // with an empty memory, Bk = δ I
   double identity_multiple(LBFGSHessian& hessian) {
      EXPECT_EQ(hessian.get_correction_rank(), 0u);
      const Vector<double> vector{1., 0.};
      Vector<double> product(2);
      hessian.compute_hessian_vector_product({}, vector.view(), 1., Vector<double>(1), product.view());
      EXPECT_EQ(product[1], 0.);
      return product[0];
   }

   // product with the current approximation (forces the recomputation of the representation, hence of δ)
   void multiply(LBFGSHessian& hessian) {
      const Vector<double> vector{1., 0.};
      Vector<double> product(2);
      hessian.compute_hessian_vector_product({}, vector.view(), 1., Vector<double>(1), product.view());
   }

   // an accepted pair with curvature 3 (δ = 3 once the representation is recomputed), then two consecutive pairs with
   // curvature 1 - λ that are skipped: the memory is reset
   double delta_after_reset(double multiplier) {
      const auto model = quadratic_model();
      Options options;
      DefaultOptions::load(options);
      EXPECT_EQ(options.get_unsigned_int("LBFGS_max_skips_before_reset"), 2u);
      LBFGSHessian hessian(model, 1., options);
      Statistics statistics;
      hessian.initialize_statistics(statistics);
      notify_pair(hessian, statistics, model, -2.); // curvature 3: accepted
      multiply(hessian);
      EXPECT_EQ(hessian.get_correction_rank(), 2u);
      notify_pair(hessian, statistics, model, multiplier); // skipped
      EXPECT_EQ(hessian.get_correction_rank(), 2u);
      notify_pair(hessian, statistics, model, multiplier); // skipped again: reset
      return identity_multiple(hessian);
   }
} // namespace

// a reset after strong negative curvature (sᵀy / sᵀs = -7) must not stiffen Bk = δ I: δ keeps its value (3)
TEST(LBFGSReset, ResetDoesNotIncreaseDeltaAfterNegativeCurvature) {
   EXPECT_DOUBLE_EQ(delta_after_reset(8.), 3.);
}

// a reset after weak curvature (sᵀy / sᵀs = -0.5) lowers δ to its magnitude
TEST(LBFGSReset, ResetLowersDeltaToWeakCurvatureMagnitude) {
   EXPECT_DOUBLE_EQ(delta_after_reset(1.5), 0.5);
}

// no curvature along the latest pair (e.g. bilinear terms whose other factor sits at a bound): δ is the lower bound
TEST(LBFGSReset, ResetWithoutObservedCurvatureUsesLowerBound) {
   const auto model = quadratic_model();
   Options options;
   DefaultOptions::load(options);
   LBFGSHessian hessian(model, 1., options);
   Statistics statistics;
   hessian.initialize_statistics(statistics);
   notify_pair(hessian, statistics, model, 1.); // curvature 0: skipped
   notify_pair(hessian, statistics, model, 1.); // skipped again: reset
   EXPECT_DOUBLE_EQ(identity_multiple(hessian), options.get_double("quasi_newton_delta_lower_bound"));
}
