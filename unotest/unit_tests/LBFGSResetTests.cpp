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

   // feed the pair s = (h, k h) at x = (1, 1) with the constraint multiplier λ: y = h (1 - k λ, k - λ). For k = 1,
   // y = (1 - λ) s, i.e. sᵀy / sᵀs = 1 - λ
   void notify_pair(LBFGSHessian& hessian, Statistics& statistics, const Model& model, double multiplier, double k = 1.) {
      const double step = std::ldexp(1., -10);
      Iterate current(2, 1), trial(2, 1);
      current.primals = Vector<double>{1., 1.};
      trial.primals = Vector<double>{1. + step, 1. + k * step};
      trial.multipliers.constraints[0] = multiplier;
      Evaluations current_evaluations(model), trial_evaluations(model);
      hessian.notify_trial_iterate(statistics, current, trial, current_evaluations, trial_evaluations);
   }

   // with an empty memory, Bk = δ I
   double identity_multiple(LBFGSHessian& hessian) {
      EXPECT_EQ(hessian.get_correction_rank(), 0u);
      const Vector<double> vector{1., 0.};
      Vector<double> product(2);
      Evaluations evaluations(quadratic_model());
      hessian.compute_hessian_vector_product({}, vector.view(), 1., Vector<double>(1), product.view(), evaluations);
      EXPECT_EQ(product[1], 0.);
      return product[0];
   }

   // product with the current approximation (forces the recomputation of the representation, hence of δ)
   void multiply(LBFGSHessian& hessian) {
      const Vector<double> vector{1., 0.};
      Vector<double> product(2);
      Evaluations evaluations(quadratic_model());
      hessian.compute_hessian_vector_product({}, vector.view(), 1., Vector<double>(1), product.view(), evaluations);
   }

   // an accepted pair with curvature 3 (δ = 3 once the representation is recomputed), then two consecutive pairs
   // s = (h, k h) that are skipped: the memory is reset
   double delta_after_reset(double multiplier, double k = 1.) {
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
      notify_pair(hessian, statistics, model, multiplier, k); // skipped
      EXPECT_EQ(hessian.get_correction_rank(), 2u);
      notify_pair(hessian, statistics, model, multiplier, k); // skipped again: reset
      return identity_multiple(hessian);
   }
} // namespace

// a reset after genuine negative curvature (y parallel to s, sᵀy / sᵀs = -7 or -0.5) says nothing about the positive
// curvature that Bk models: δ, estimated from the dropped memory (3), is kept, whether the magnitude is above or below it
TEST(LBFGSReset, ResetKeepsEstimatedDeltaAfterStrongNegativeCurvature) {
   EXPECT_DOUBLE_EQ(delta_after_reset(8.), 3.);
}

TEST(LBFGSReset, ResetKeepsEstimatedDeltaAfterNegativeCurvatureBelowIt) {
   EXPECT_DOUBLE_EQ(delta_after_reset(1.5), 3.);
}

// negligible curvature along s (y nearly orthogonal to s): with s = (h, 2h) and λ = 5/4 + η, sᵀy = -4 η h² and
// |cos(s, y)| ≈ 1e-6. δ (3) is lowered to |sᵀy| / sᵀs = 4 η / 5
TEST(LBFGSReset, ResetLowersEstimatedDeltaAfterNegligibleCurvature) {
   const double eta = std::ldexp(1., -20);
   const double expected_delta = 4. * eta / 5.;
   EXPECT_NEAR(delta_after_reset(1.25 + eta, 2.), expected_delta, 1e-6 * expected_delta);
}

// no pair was ever accepted: δ is still its initial (arbitrary) value 1, and the magnitude of the curvature observed along
// the latest pair (sᵀy / sᵀs = -7) is the only scale information
TEST(LBFGSReset, ResetWithoutEstimatedDeltaUsesCurvatureMagnitude) {
   const auto model = quadratic_model();
   Options options;
   DefaultOptions::load(options);
   LBFGSHessian hessian(model, 1., options);
   Statistics statistics;
   hessian.initialize_statistics(statistics);
   notify_pair(hessian, statistics, model, 8.); // curvature -7: skipped
   notify_pair(hessian, statistics, model, 8.); // skipped again: reset
   EXPECT_DOUBLE_EQ(identity_multiple(hessian), 7.);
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
