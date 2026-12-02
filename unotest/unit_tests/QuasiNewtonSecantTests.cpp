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
   DenseTestModel quadratic_model() {
      return DenseTestModel("secant", 2, 1, ProblemType::NONLINEAR,
         [](const Vector<double>& x) { return (x[0] * x[0] + x[1] * x[1]) / 2.; },
         [](const Vector<double>& x, Vector<double>& gradient) { gradient = x; },
         [](const Vector<double>& x, Vector<double>& constraints) { constraints[0] = x[0] * x[1]; },
         [](const Vector<double>& x, double* jacobian) { jacobian[0] = x[1]; jacobian[1] = x[0]; },
         [](const Vector<double>&, double weight, const Vector<double>& multipliers, double* hessian) {
            hessian[0] = weight; hessian[1] = -multipliers[0]; hessian[2] = weight;
         },
         {0., 0.}, {2., 2.}, {1.}, {1.}, {1., 1.});
   }

   class SecantLBFGS: public LBFGSHessian {
   public:
      using LBFGSHessian::LBFGSHessian;
      using QuasiNewtonHessian::compute_candidate_pair;
      using QuasiNewtonHessian::latest_y;
   };
} // namespace

TEST(QuasiNewtonSecant, ConstantBoundMultipliersDoNotEraseCurvature) {
   const auto model = quadratic_model();
   Options options;
   DefaultOptions::load(options);
   LBFGSHessian hessian(model, 1., options);
   Statistics statistics;
   hessian.initialize_statistics(statistics);
   Iterate current(2, 1), trial(2, 1);
   current.primals = Vector<double>{1., 1.};
   trial.primals = Vector<double>{1. + std::ldexp(1., -33), 1.};
   trial.multipliers.lower_bounds.fill(1e8);
   trial.multipliers.upper_bounds.fill(-1e8);
   Evaluations current_evaluations(model), trial_evaluations(model);

   hessian.notify_trial_iterate(statistics, current, trial, current_evaluations, trial_evaluations);
   EXPECT_EQ(hessian.get_correction_rank(), 2u);
}

TEST(QuasiNewtonSecant, UsesObjectiveWeightAndTrialConstraintMultipliers) {
   const auto model = quadratic_model();
   Options options;
   DefaultOptions::load(options);
   const double step = std::ldexp(1., -33);
   Iterate current(2, 1), trial(2, 1);
   current.primals = Vector<double>{1., 1.};
   trial.primals = Vector<double>{1. + step, 1. - step};
   current.multipliers.constraints[0] = 512.;
   trial.multipliers.constraints[0] = 0.25;
   trial.multipliers.lower_bounds = Vector<double>{1e8, 4e8};
   trial.multipliers.upper_bounds = Vector<double>{-1e8, -2e8};
   Evaluations current_evaluations(model), trial_evaluations(model);

   for (const double weight: {0., 2.}) {
      SecantLBFGS hessian(model, weight, options);
      hessian.compute_candidate_pair(current, trial, current_evaluations, trial_evaluations);
      EXPECT_DOUBLE_EQ(hessian.latest_y[0], (weight + 0.25) * step);
      EXPECT_DOUBLE_EQ(hessian.latest_y[1], -(weight + 0.25) * step);
   }
}
