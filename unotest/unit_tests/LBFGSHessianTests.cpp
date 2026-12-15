// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Unit tests of the L-BFGS Hessian model: Powell damping of the (s, y) pairs with negative curvature and robustness of
// the compact representation to linearly dependent steps

#include <cmath>
#include <vector>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/LBFGSHessian.hpp"
#include "ingredients/hessian_models/quasi_newton/inverse/InverseLBFGSHessian.hpp"
#include "linear_algebra/Vector.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"

using namespace uno;

namespace {
   // f(x) = 1/2 xᵀ diag(h) x, unconstrained
   DenseTestModel quadratic_model(std::vector<double> h) {
      const size_t n = h.size();
      return DenseTestModel("quadratic", n, 0, ProblemType::NONLINEAR,
         [=](const Vector<double>& x) {
            double f = 0.;
            for (size_t i = 0; i < n; ++i) f += 0.5 * h[i] * x[i] * x[i];
            return f;
         },
         [=](const Vector<double>& x, Vector<double>& g) { for (size_t i = 0; i < n; ++i) g[i] = h[i] * x[i]; },
         [](const Vector<double>&, Vector<double>&) { }, [](const Vector<double>&, double*) { },
         [](const Vector<double>&, double, const Vector<double>&, double*) { },
         std::vector<double>(n, -Inf), std::vector<double>(n, Inf), {}, {}, std::vector<double>(n, 0.));
   }

   class LBFGSHessianTest: public testing::Test {
   protected:
      Options options{};
      Statistics statistics{};
      // the logger level is that of the thread: restored for the other tests
      const Level logger_level{Logger::level()};

      void SetUp() override {
         DefaultOptions::load(this->options);
         Logger::set_level(SILENT);
      }

      void TearDown() override {
         Logger::set_level(this->logger_level);
      }

      // notify the Hessian model of the step from x to x_trial
      static void notify(LBFGSHessian& hessian, const Model& model, Statistics& statistics, const std::vector<double>& x,
            const std::vector<double>& x_trial) {
         Iterate current_iterate(model.number_variables, model.number_constraints);
         Iterate trial_iterate(model.number_variables, model.number_constraints);
         for (size_t i = 0; i < model.number_variables; ++i) {
            current_iterate.primals[i] = x[i];
            trial_iterate.primals[i] = x_trial[i];
         }
         Evaluations current_evaluations(model), trial_evaluations(model);
         hessian.notify_trial_iterate(statistics, current_iterate, trial_iterate, current_evaluations, trial_evaluations);
      }

      static Vector<double> product(LBFGSHessian& hessian, const Model& model, const std::vector<double>& v) {
         Vector<double> vector(v.size()), result(v.size());
         for (size_t i = 0; i < v.size(); ++i) vector[i] = v[i];
         const Vector<double> x(model.number_variables);
         Evaluations evaluations(model);
         hessian.compute_hessian_vector_product(x.view(), vector.view(), 1., Vector<double>{}, result.view(), evaluations);
         return result;
      }
   };
} // namespace

// a pair with negative curvature is damped (not skipped): y is replaced by r = θ y + (1 - θ) B s with sᵀr = 0.2 sᵀBs
TEST_F(LBFGSHessianTest, NegativeCurvatureIsDamped) {
   this->options.set_double("LBFGS_damping_threshold", 0.2);
   const DenseTestModel model = quadratic_model({-1., 1.});
   LBFGSHessian hessian(model, 1., this->options);
   hessian.initialize_statistics(this->statistics);
   // s = (1, 0), y = (-1, 0): sᵀy = -1 < 0. With B = I: sᵀBs = 1, θ = 0.8 / 2 = 0.4, r = (0.2, 0)
   notify(hessian, model, this->statistics, {1., 0.}, {2., 0.});
   EXPECT_EQ(hessian.get_correction_rank(), 2); // one pair (U and V columns)
   // secant equation with the damped pair: B s = r
   const Vector<double> Bs = product(hessian, model, {1., 0.});
   EXPECT_NEAR(Bs[0], 0.2, 1e-14);
   EXPECT_NEAR(Bs[1], 0., 1e-14);
   // B remains positive definite
   for (const std::vector<double>& v: std::vector<std::vector<double>>{{1., 0.}, {0., 1.}, {1., -1.}, {-3., 2.}}) {
      const Vector<double> Bv = product(hessian, model, v);
      EXPECT_LT(0., Bv[0] * v[0] + Bv[1] * v[1]);
   }
}

// without damping, the pairs with negative curvature are skipped and the memory is eventually reset
TEST_F(LBFGSHessianTest, NegativeCurvatureIsSkippedWithoutDamping) {
   this->options.set_double("LBFGS_damping_threshold", 0.);
   const DenseTestModel model = quadratic_model({-1., 1.});
   LBFGSHessian hessian(model, 1., this->options);
   hessian.initialize_statistics(this->statistics);
   notify(hessian, model, this->statistics, {0., 1.}, {0., 2.}); // positive curvature: accepted
   EXPECT_EQ(hessian.get_correction_rank(), 2);
   notify(hessian, model, this->statistics, {1., 0.}, {2., 0.}); // negative curvature: skipped
   EXPECT_EQ(hessian.get_correction_rank(), 2);
   notify(hessian, model, this->statistics, {1., 0.}, {3., 0.}); // skipped again: reset
   EXPECT_EQ(hessian.get_correction_rank(), 0);
}

// a pair with sufficient curvature (sᵀy >= 0.2 sᵀBs) is not modified: the exact secant equation holds
TEST_F(LBFGSHessianTest, PositiveCurvatureIsNotDamped) {
   this->options.set_double("LBFGS_damping_threshold", 0.2);
   const DenseTestModel model = quadratic_model({3., 1.});
   LBFGSHessian hessian(model, 1., this->options);
   hessian.initialize_statistics(this->statistics);
   notify(hessian, model, this->statistics, {1., 0.}, {2., 0.}); // s = (1, 0), y = (3, 0)
   const Vector<double> Bs = product(hessian, model, {1., 0.});
   EXPECT_NEAR(Bs[0], 3., 1e-14);
   EXPECT_NEAR(Bs[1], 0., 1e-14);
}

// more pairs than variables: the columns of S are linearly dependent and M may be singular. The oldest pairs are
// dropped instead of failing, the newest pair is kept (secant equation) and B remains positive definite
TEST_F(LBFGSHessianTest, LinearlyDependentStepsDoNotBreakTheRepresentation) {
   this->options.set_double("LBFGS_damping_threshold", 0.2);
   this->options.set_integer("quasi_newton_memory_size", 6);
   const DenseTestModel model = quadratic_model({1., 4.});
   LBFGSHessian hessian(model, 1., this->options);
   hessian.initialize_statistics(this->statistics);
   const std::vector<std::vector<double>> points{{0., 0.}, {1., 0.}, {1., 1.}, {2., 2.}, {3., 2.5}, {3.5, 3.}, {5., 3.5}};
   for (size_t k = 0; k + 1 < points.size(); ++k) {
      notify(hessian, model, this->statistics, points[k], points[k + 1]);
      // the products must be computable (no exception) and B positive definite
      for (const std::vector<double>& v: std::vector<std::vector<double>>{{1., 0.}, {0., 1.}, {1., -1.}}) {
         Vector<double> Bv(2);
         ASSERT_NO_THROW(Bv = product(hessian, model, v));
         ASSERT_TRUE(std::isfinite(Bv[0]) && std::isfinite(Bv[1]));
         EXPECT_LT(0., Bv[0] * v[0] + Bv[1] * v[1]);
      }
      // secant equation for the newest pair: B s = y = diag(1, 4) s
      const std::vector<double> s{points[k + 1][0] - points[k][0], points[k + 1][1] - points[k][1]};
      const Vector<double> Bs = product(hessian, model, s);
      EXPECT_NEAR(Bs[0], s[0], 1e-8);
      EXPECT_NEAR(Bs[1], 4. * s[1], 1e-8);
   }
   EXPECT_LE(hessian.get_correction_rank(), 2 * 6);
}

// f(x) = exp(x) with the steps -45 -> -44 -> 0: the first pair has a curvature D0 ~ 2e-20 negligible against that of
// the second pair, and M = [[δ s0², δ s0 s1], [δ s0 s1, δ s1² + (s1 y0)²/D0]] (δ ≈ 1/44, s0 = 1, s1 = 44) is singular in
// floating-point arithmetic: its second Cholesky pivot 1936 D0 ~ 3e-17 is far below the rounding error on M_11 = 44.
// Depending on the platform (rounding, fused multiply-adds), the computed pivot is zero, negative or of the order of
// the rounding error: in all cases, the oldest pair is dropped and the secant equation of the newest pair holds
TEST_F(LBFGSHessianTest, NumericallySingularMiddleMatrixDropsOldestPair) {
   // without damping (the damping would give the first pair a curvature s0ᵀr0 = 0.2 s0ᵀBs0 that is not negligible)
   this->options.set_double("LBFGS_damping_threshold", 0.);
   const DenseTestModel model("exponential", 1, 0, ProblemType::NONLINEAR,
      [](const Vector<double>& x) { return std::exp(x[0]); },
      [](const Vector<double>& x, Vector<double>& g) { g[0] = std::exp(x[0]); },
      [](const Vector<double>&, Vector<double>&) { }, [](const Vector<double>&, double*) { },
      [](const Vector<double>&, double, const Vector<double>&, double*) { },
      {-Inf}, {Inf}, {}, {}, {0.});
   LBFGSHessian hessian(model, 1., this->options);
   hessian.initialize_statistics(this->statistics);
   notify(hessian, model, this->statistics, {-45.}, {-44.});
   notify(hessian, model, this->statistics, {-44.}, {0.});
   Vector<double> Bs(1);
   ASSERT_NO_THROW(Bs = product(hessian, model, {44.}));
   EXPECT_NEAR(Bs[0], 1. - std::exp(-44.), 1e-12);
   EXPECT_EQ(hessian.get_correction_rank(), 2); // the oldest pair was dropped
}

// same configuration with other step lengths and positions: whatever the rounding of the second pivot, the
// factorization is rejected and the oldest pair is dropped
TEST_F(LBFGSHessianTest, NumericallySingularMiddleMatrixIsDetectedIndependentlyOfRounding) {
   this->options.set_double("LBFGS_damping_threshold", 0.);
   const DenseTestModel model("exponential", 1, 0, ProblemType::NONLINEAR,
      [](const Vector<double>& x) { return std::exp(x[0]); },
      [](const Vector<double>& x, Vector<double>& g) { g[0] = std::exp(x[0]); },
      [](const Vector<double>&, Vector<double>&) { }, [](const Vector<double>&, double*) { },
      [](const Vector<double>&, double, const Vector<double>&, double*) { },
      {-Inf}, {Inf}, {}, {}, {0.});
   for (const double x0: {-45., -46., -47., -50.}) {
      for (const double first_step: {0.5, 1., 1.5, 2., 3.}) {
         for (const double x2: {0., 0.5, -1., -3.}) {
            LBFGSHessian hessian(model, 1., this->options);
            hessian.initialize_statistics(this->statistics);
            const double x1 = x0 + first_step;
            notify(hessian, model, this->statistics, {x0}, {x1});
            notify(hessian, model, this->statistics, {x1}, {x2});
            Vector<double> Bs(1);
            ASSERT_NO_THROW(Bs = product(hessian, model, {x2 - x1}));
            EXPECT_NEAR(Bs[0], std::exp(x2) - std::exp(x1), 1e-12 * std::exp(x2)) << x0 << ' ' << first_step << ' ' << x2;
            EXPECT_EQ(hessian.get_correction_rank(), 2) << x0 << ' ' << first_step << ' ' << x2;
         }
      }
   }
}

// the damping is disabled by default: a pair with negative curvature is skipped
TEST_F(LBFGSHessianTest, DampingIsDisabledByDefault) {
   EXPECT_EQ(this->options.get_double("LBFGS_damping_threshold"), 0.);
   const DenseTestModel model = quadratic_model({-1., 1.});
   LBFGSHessian hessian(model, 1., this->options);
   hessian.initialize_statistics(this->statistics);
   notify(hessian, model, this->statistics, {1., 0.}, {2., 0.});
   EXPECT_EQ(hessian.get_correction_rank(), 0);
}

TEST_F(LBFGSHessianTest, InvalidDampingThresholdIsRejected) {
   const DenseTestModel model = quadratic_model({1., 1.});
   for (const double threshold: {-0.1, 1., 2.}) {
      this->options.set_double("LBFGS_damping_threshold", threshold);
      EXPECT_THROW(LBFGSHessian(model, 1., this->options), std::runtime_error);
   }
}

// inverse L-BFGS (unconstrained problems): on a quadratic with exact pairs along conjugate (here, coordinate) directions,
// the inverse Hessian approximation is the inverse of the Hessian. The products reuse preallocated temporaries: repeated
// products (with memories of different sizes) give the same results
TEST_F(LBFGSHessianTest, InverseLBFGSProductsAreTheInverseHessianProducts) {
   const DenseTestModel model = quadratic_model({3., 1.});
   InverseLBFGSHessian hessian(model, this->options);
   hessian.initialize_statistics(this->statistics);
   const auto notify_inverse = [&](const std::vector<double>& x, const std::vector<double>& x_trial) {
      Iterate current_iterate(2, 0), trial_iterate(2, 0);
      for (size_t i = 0; i < 2; ++i) {
         current_iterate.primals[i] = x[i];
         trial_iterate.primals[i] = x_trial[i];
      }
      Evaluations current_evaluations(model), trial_evaluations(model);
      hessian.notify_trial_iterate(this->statistics, current_iterate, trial_iterate, current_evaluations, trial_evaluations);
   };
   const auto inverse_product = [&](const std::vector<double>& v) {
      std::vector<double> result(2);
      hessian.compute_inverse_hessian_vector_product(nullptr, v.data(), result.data());
      return result;
   };
   // one pair: the secant equation H y = s
   notify_inverse({0., 0.}, {1., 0.}); // s = (1, 0), y = (3, 0)
   std::vector<double> Hy = inverse_product({3., 0.});
   EXPECT_NEAR(Hy[0], 1., 1e-14);
   EXPECT_NEAR(Hy[1], 0., 1e-14);
   // two pairs: H = diag(1/3, 1)
   notify_inverse({1., 0.}, {1., 1.}); // s = (0, 1), y = (0, 1)
   for (size_t repetition = 0; repetition < 2; ++repetition) {
      const std::vector<double> Hv = inverse_product({1., 1.});
      EXPECT_NEAR(Hv[0], 1./3., 1e-14);
      EXPECT_NEAR(Hv[1], 1., 1e-14);
   }
}
