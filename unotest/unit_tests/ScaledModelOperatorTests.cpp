// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The function scaling (ScaledModel) forwards the Jacobian operators of the model, scaled like the explicit Jacobian:
// (D J) v and (D J)^T v, with D the constraint scaling

#include <gtest/gtest.h>
#include <vector>
#include "../DenseTestModel.hpp"
#include "model/ScaledModel.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "tools/Infinity.hpp"

using namespace uno;

namespace {
   // c(x) = (1000 x0 + x1, x0 - 2 x1): the first row of the Jacobian is scaled with the default threshold (100)
   void dense_jacobian(const Vector<double>& /*x*/, double* values) {
      values[0] = 1000.; values[1] = 1.;
      values[2] = 1.; values[3] = -2.;
   }

   class ModelWithJacobianOperators: public DenseTestModel {
   public:
      ModelWithJacobianOperators(): DenseTestModel("operators", 2, 2, ProblemType::LINEAR,
            [](const Vector<double>& x) { return x[0] + x[1]; },
            [](const Vector<double>&, Vector<double>& g) { g[0] = 1.; g[1] = 1.; },
            [](const Vector<double>& x, Vector<double>& c) { c[0] = 1000.*x[0] + x[1]; c[1] = x[0] - 2.*x[1]; },
            dense_jacobian,
            [](const Vector<double>&, double, const Vector<double>&, double* H) { H[0] = H[1] = H[2] = 0.; },
            {-Inf, -Inf}, {Inf, Inf}, {0., 0.}, {Inf, Inf}, {1., 1.}) { }

      [[nodiscard]] bool has_jacobian_operator() const override { return true; }
      [[nodiscard]] bool has_jacobian_transposed_operator() const override { return true; }

      void compute_jacobian_vector_product(EvaluationContext& /*context*/, const double* /*x*/, const double* vector,
            double* result) const override {
         double J[4];
         dense_jacobian(Vector<double>(2), J);
         result[0] = J[0]*vector[0] + J[1]*vector[1];
         result[1] = J[2]*vector[0] + J[3]*vector[1];
      }

      void compute_jacobian_transposed_vector_product(EvaluationContext& /*context*/, const double* /*x*/, const double* vector,
            double* result) const override {
         double J[4];
         dense_jacobian(Vector<double>(2), J);
         result[0] = J[0]*vector[0] + J[2]*vector[1];
         result[1] = J[1]*vector[0] + J[3]*vector[1];
      }
   };

   // compares the operators of the scaled model with the explicit (scaled) Jacobian
   void check_operators(bool use_function_scaling) {
      const ModelWithJacobianOperators model{};
      Options options;
      DefaultOptions::load(options);
      options.set_bool("use_function_scaling", use_function_scaling);
      const Vector<double> x{1., 1.};
      const ScaledModel scaled_model(model, x, options);
      ASSERT_TRUE(scaled_model.has_jacobian_operator());
      ASSERT_TRUE(scaled_model.has_jacobian_transposed_operator());

      std::vector<double> J(4);
      const auto context = scaled_model.create_evaluation_context();
      scaled_model.evaluate_jacobian(*context, x, J.data());
      if (use_function_scaling) {
         EXPECT_DOUBLE_EQ(J[0], 100.); // the first row is scaled by 0.1
      }
      const double v[2] = {3., -5.};
      double Jv[2], JTv[2];
      scaled_model.compute_jacobian_vector_product(*context, x.data(), v, Jv);
      scaled_model.compute_jacobian_transposed_vector_product(*context, x.data(), v, JTv);
      EXPECT_DOUBLE_EQ(Jv[0], J[0]*v[0] + J[1]*v[1]);
      EXPECT_DOUBLE_EQ(Jv[1], J[2]*v[0] + J[3]*v[1]);
      EXPECT_DOUBLE_EQ(JTv[0], J[0]*v[0] + J[2]*v[1]);
      EXPECT_DOUBLE_EQ(JTv[1], J[1]*v[0] + J[3]*v[1]);
   }
} // namespace

TEST(ScaledModelOperators, ScaledJacobianOperatorsMatchTheScaledJacobian) {
   check_operators(true);
}

TEST(ScaledModelOperators, OperatorsAreForwardedWithoutScaling) {
   check_operators(false);
}
