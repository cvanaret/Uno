// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The second-order routines of the classic ASL (sphes, hvcomp) work at the most recently evaluated point, not at the
// point passed as argument, and the ASL is a single evaluation workspace shared by the evaluation contexts. AMPLModel
// must nevertheless evaluate the Lagrangian Hessian and the Hessian-vector products at the requested point, also after
// evaluations at another (trial) point in another context, and without side effects on later evaluations. As in Uno,
// the current and trial points are evaluated in their own contexts. The model is hs015, whose derivatives are known
// analytically

#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <gtest/gtest.h>
#include "AMPLModel.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"

using namespace uno;

namespace {
   using DenseMatrix = std::array<std::array<double, 2>, 2>;

   // hs015: min 100 (x1 - x0^2)^2 + (1 - x0)^2  s.t.  x0 x1 >= 1,  x0 + x1^2 >= 0,  x0 <= 0.5
   double hs015_objective(const Vector<double>& x) {
      return 100. * (x[1] - x[0] * x[0]) * (x[1] - x[0] * x[0]) + (1. - x[0]) * (1. - x[0]);
   }

   std::array<double, 2> hs015_constraints(const Vector<double>& x) {
      return {x[0] * x[1], x[0] + x[1] * x[1]};
   }

   // Lagrangian Hessian with Uno's sign convention: sigma ∇²f(x) - sum_j y_j ∇²c_j(x)
   DenseMatrix hs015_lagrangian_hessian(const Vector<double>& x, double sigma, const Vector<double>& y) {
      const double h00 = sigma * (1200. * x[0] * x[0] - 400. * x[1] + 2.);
      const double h01 = -400. * sigma * x[0] - y[0];
      const double h11 = 200. * sigma - 2. * y[1];
      return {{{h00, h01}, {h01, h11}}};
   }

   std::array<double, 2> hs015_objective_gradient(const Vector<double>& x) {
      return {-400. * x[0] * (x[1] - x[0] * x[0]) - 2. * (1. - x[0]), 200. * (x[1] - x[0] * x[0])};
   }

   // dense Jacobian: rows c0 = x0 x1 and c1 = x0 + x1^2
   DenseMatrix hs015_jacobian(const Vector<double>& x) {
      return {{{x[1], x[0]}, {1., 2. * x[1]}}};
   }

   void expect_near_relative(double value, double reference, const std::string& message) {
      EXPECT_NEAR(value, reference, 1e-12 * (1. + std::abs(reference))) << message;
   }

   class AMPLHessianPointTests: public ::testing::Test {
   protected:
      AMPLHessianPointTests():
            model(UNO_TEST_HS015_PATH),
            constraints(model.number_constraints),
            gradient(model.number_variables),
            jacobian(model.number_jacobian_nonzeros()),
            hessian_row_indices(model.number_hessian_nonzeros()),
            hessian_column_indices(model.number_hessian_nonzeros()),
            hessian_values(model.number_hessian_nonzeros()) {
         this->model.compute_hessian_sparsity(View<uno_int>(this->hessian_row_indices.data(), this->hessian_row_indices.size()),
            View<uno_int>(this->hessian_column_indices.data(), this->hessian_column_indices.size()), 0);
      }

      void SetUp() override {
         ASSERT_EQ(this->model.number_variables, size_t{2});
         ASSERT_EQ(this->model.number_constraints, size_t{2});
         // the test is meaningful only if the Hessians at the two points differ
         const DenseMatrix H_current = hs015_lagrangian_hessian(this->current_point, this->sigma, this->y);
         const DenseMatrix H_trial = hs015_lagrangian_hessian(this->trial_point, this->sigma, this->y);
         ASSERT_GT(std::abs(H_current[0][0] - H_trial[0][0]), 1.);
      }

      // what Uno evaluates at a trial iterate: the functions only
      void evaluate_functions(EvaluationContext& context, const Vector<double>& x) {
         [[maybe_unused]] const double objective = this->model.evaluate_objective(context, x);
         this->model.evaluate_constraints(context, x, this->constraints);
      }

      // what Uno evaluates at an iterate it accepts: the functions and their first derivatives
      void evaluate_functions_and_first_derivatives(EvaluationContext& context, const Vector<double>& x) {
         this->evaluate_functions(context, x);
         this->model.evaluate_objective_gradient(context, x, this->gradient);
         this->model.evaluate_jacobian(context, x, this->jacobian.data());
      }

      // the Lagrangian Hessian of the model at x, as a dense symmetric matrix
      DenseMatrix model_lagrangian_hessian(EvaluationContext& context, const Vector<double>& x) {
         this->model.evaluate_lagrangian_hessian(context, x, this->sigma, this->y, this->hessian_values.view());
         DenseMatrix hessian{};
         for (size_t nonzero_index = 0; nonzero_index < this->hessian_values.size(); ++nonzero_index) {
            const auto row = static_cast<size_t>(this->hessian_row_indices[nonzero_index]);
            const auto column = static_cast<size_t>(this->hessian_column_indices[nonzero_index]);
            hessian[row][column] += this->hessian_values[nonzero_index];
            if (row != column) {
               hessian[column][row] += this->hessian_values[nonzero_index];
            }
         }
         return hessian;
      }

      // the Hessian-vector product of the model at x
      Vector<double> model_hessian_vector_product(EvaluationContext& context, const Vector<double>& x) {
         Vector<double> result(this->model.number_variables);
         this->model.compute_hessian_vector_product(context, x.view(), this->direction.view(), this->sigma, this->y, result.view());
         return result;
      }

      void expect_hessian(const DenseMatrix& hessian, const Vector<double>& x, const std::string& message) {
         const DenseMatrix reference = hs015_lagrangian_hessian(x, this->sigma, this->y);
         for (size_t row = 0; row < 2; ++row) {
            for (size_t column = 0; column < 2; ++column) {
               expect_near_relative(hessian[row][column], reference[row][column],
                  message + ", entry (" + std::to_string(row) + ", " + std::to_string(column) + ")");
            }
         }
      }

      void expect_hessian_vector_product(const Vector<double>& product, const Vector<double>& x, const std::string& message) {
         const DenseMatrix reference = hs015_lagrangian_hessian(x, this->sigma, this->y);
         for (size_t row = 0; row < 2; ++row) {
            const double reference_entry = reference[row][0] * this->direction[0] + reference[row][1] * this->direction[1];
            expect_near_relative(product[row], reference_entry, message + ", entry " + std::to_string(row));
         }
      }

      void expect_functions(EvaluationContext& context, const Vector<double>& x, const std::string& message) {
         expect_near_relative(this->model.evaluate_objective(context, x), hs015_objective(x), message + ", objective");
         this->model.evaluate_constraints(context, x, this->constraints);
         const std::array<double, 2> reference = hs015_constraints(x);
         for (size_t constraint_index = 0; constraint_index < 2; ++constraint_index) {
            expect_near_relative(this->constraints[constraint_index], reference[constraint_index],
               message + ", constraint " + std::to_string(constraint_index));
         }
      }

      const AMPLModel model;
      // evaluation contexts of the current and trial points
      const std::unique_ptr<EvaluationContext> current_context{this->model.create_evaluation_context()};
      const std::unique_ptr<EvaluationContext> trial_context{this->model.create_evaluation_context()};
      const Vector<double> current_point{-2., 1.}; // initial point of hs015.nl
      const Vector<double> trial_point{0.4, 2.5};
      const double sigma{0.7};
      const Vector<double> y{1.3, -0.4};
      const Vector<double> direction{0.3, -1.1};
      Vector<double> constraints;
      Vector<double> gradient;
      std::vector<double> jacobian;
      std::vector<uno_int> hessian_row_indices;
      std::vector<uno_int> hessian_column_indices;
      Vector<double> hessian_values;
   };
} // namespace

// the acceptance path of Uno: the Hessian is evaluated after the first-order evaluations at the same point
TEST_F(AMPLHessianPointTests, HessianAfterFirstOrderEvaluationsAtSamePoint) {
   this->evaluate_functions_and_first_derivatives(*this->current_context, this->current_point);
   this->expect_hessian(this->model_lagrangian_hessian(*this->current_context, this->current_point), this->current_point,
      "Hessian at the current point");
}

// e.g. a failed line search followed by a switch to the feasibility restoration: the Hessian is evaluated at the current
// point after evaluations at trial points, and the evaluations at the current point are cached by Uno
TEST_F(AMPLHessianPointTests, HessianAtCurrentPointAfterTrialEvaluations) {
   this->evaluate_functions_and_first_derivatives(*this->current_context, this->current_point);
   this->evaluate_functions(*this->trial_context, this->trial_point);
   this->expect_hessian(this->model_lagrangian_hessian(*this->current_context, this->current_point), this->current_point,
      "Hessian at the current point after evaluations at a trial point");
}

// e.g. a trust-region method: the subproblem is solved again at the current point (Hessian-vector products) after the
// rejection of a trial point
TEST_F(AMPLHessianPointTests, HessianVectorProductsAtCurrentPointAfterTrialEvaluations) {
   this->evaluate_functions_and_first_derivatives(*this->current_context, this->current_point);
   this->evaluate_functions(*this->trial_context, this->trial_point);
   this->expect_hessian_vector_product(this->model_hessian_vector_product(*this->current_context, this->current_point),
      this->current_point, "first Hessian-vector product at the current point after evaluations at a trial point");
   // several products at the same point (Krylov method, BQPD)
   this->expect_hessian_vector_product(this->model_hessian_vector_product(*this->current_context, this->current_point),
      this->current_point, "second Hessian-vector product at the current point");
}

// the second-order evaluations must not leave the ASL in a state where later evaluations are performed at another point
TEST_F(AMPLHessianPointTests, EvaluationsAfterSecondOrderEvaluationsAreAtTheRequestedPoint) {
   this->evaluate_functions(*this->trial_context, this->trial_point);
   [[maybe_unused]] const DenseMatrix hessian = this->model_lagrangian_hessian(*this->current_context, this->current_point);
   this->expect_functions(*this->trial_context, this->trial_point, "functions at the trial point after the Hessian at the current point");

   this->evaluate_functions(*this->trial_context, this->trial_point);
   [[maybe_unused]] const Vector<double> product = this->model_hessian_vector_product(*this->current_context, this->current_point);
   this->expect_functions(*this->trial_context, this->trial_point,
      "functions at the trial point after a Hessian-vector product at the current point");
}

// the trial point is accepted: the first-order evaluations at the trial point, then the Hessian there
TEST_F(AMPLHessianPointTests, HessianAtAcceptedTrialPoint) {
   this->evaluate_functions_and_first_derivatives(*this->current_context, this->current_point);
   [[maybe_unused]] const DenseMatrix hessian = this->model_lagrangian_hessian(*this->current_context, this->current_point);
   this->evaluate_functions_and_first_derivatives(*this->trial_context, this->trial_point);
   this->expect_hessian(this->model_lagrangian_hessian(*this->trial_context, this->trial_point), this->trial_point,
      "Hessian at the accepted trial point");
   this->expect_hessian_vector_product(this->model_hessian_vector_product(*this->trial_context, this->trial_point), this->trial_point,
      "Hessian-vector product at the accepted trial point");
}

// the first derivatives at the current point after the evaluation of a trial point in its own context (e.g. the
// least-squares multipliers or the restoration phase at the current point)
TEST_F(AMPLHessianPointTests, FirstDerivativesAtCurrentPointAfterTrialEvaluations) {
   this->evaluate_functions(*this->current_context, this->current_point);
   this->evaluate_functions(*this->trial_context, this->trial_point);
   this->model.evaluate_objective_gradient(*this->current_context, this->current_point, this->gradient);
   this->model.evaluate_jacobian(*this->current_context, this->current_point, this->jacobian.data());

   const std::array<double, 2> reference_gradient = hs015_objective_gradient(this->current_point);
   for (size_t variable_index = 0; variable_index < 2; ++variable_index) {
      expect_near_relative(this->gradient[variable_index], reference_gradient[variable_index],
         "objective gradient, entry " + std::to_string(variable_index));
   }
   const DenseMatrix reference_jacobian = hs015_jacobian(this->current_point);
   const auto row_indices = this->model.get_jacobian_row_indices();
   const auto column_indices = this->model.get_jacobian_column_indices();
   for (size_t nonzero_index = 0; nonzero_index < this->jacobian.size(); ++nonzero_index) {
      const auto row = static_cast<size_t>(row_indices[nonzero_index]);
      const auto column = static_cast<size_t>(column_indices[nonzero_index]);
      expect_near_relative(this->jacobian[nonzero_index], reference_jacobian[row][column],
         "Jacobian, entry (" + std::to_string(row) + ", " + std::to_string(column) + ")");
   }
}

// a context may be reused for another point (e.g. the next trial iterate)
TEST_F(AMPLHessianPointTests, ContextReusedForAnotherPoint) {
   this->evaluate_functions_and_first_derivatives(*this->current_context, this->current_point);
   this->evaluate_functions(*this->trial_context, this->trial_point);
   const Vector<double> next_trial_point{-1., 1.5};
   this->expect_functions(*this->trial_context, next_trial_point, "functions at the next trial point");
   this->expect_hessian(this->model_lagrangian_hessian(*this->trial_context, next_trial_point), next_trial_point,
      "Hessian at the next trial point");
}
