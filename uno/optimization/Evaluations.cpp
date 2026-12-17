// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "Evaluations.hpp"
#include "model/Model.hpp"
#include "optimization/EvaluationErrors.hpp"

namespace uno {
   Evaluations::Evaluations(const Model& model):
      constraints(model.number_constraints),
      objective_gradient(model.number_variables),
      jacobian_values(model.number_jacobian_nonzeros()) {
   }

   Evaluations::Evaluations(const Evaluations& other):
      objective(other.objective),
      constraints(other.constraints),
      objective_gradient(other.objective_gradient),
      jacobian_values(other.jacobian_values),
      is_objective_computed(other.is_objective_computed),
      are_constraints_computed(other.are_constraints_computed),
      is_objective_gradient_computed(other.is_objective_gradient_computed),
      is_jacobian_computed(other.is_jacobian_computed),
      may_call_user_functions(other.may_call_user_functions) {
   }

   Evaluations& Evaluations::operator=(const Evaluations& other) {
      if (this != &other) {
         this->copy_values(other);
      }
      return *this;
   }

   void Evaluations::copy_values(const Evaluations& other) {
      this->objective = other.objective;
      this->constraints = other.constraints;
      this->objective_gradient = other.objective_gradient;
      this->jacobian_values = other.jacobian_values;
      this->is_objective_computed = other.is_objective_computed;
      this->are_constraints_computed = other.are_constraints_computed;
      this->is_objective_gradient_computed = other.is_objective_gradient_computed;
      this->is_jacobian_computed = other.is_jacobian_computed;
      this->may_call_user_functions = other.may_call_user_functions;
   }

   EvaluationContext& Evaluations::get_context(const Model& model) {
      if (this->context == nullptr) {
         this->context = model.create_evaluation_context();
      }
      return *this->context;
   }

   static bool invalid_value(double value) {
      return is_infinite(value) || std::isnan(value);
   }

   void Evaluations::evaluate_objective(const Model& model, const Vector<double>& primals) {
      if (!this->is_objective_computed) {
         this->objective = model.evaluate_objective(primals, this->get_context(model));
         // NaN or +inf: evaluation error. -inf (minimization sense): unbounded, handled by the acceptance test
         if (std::isnan(this->objective) || objective == Inf) {
            throw FunctionEvaluationError();
         }
         this->is_objective_computed = true;
      }
   }

   void Evaluations::evaluate_constraints(const Model& model, const Vector<double>& primals) {
      if (!this->are_constraints_computed) {
         if (model.is_constrained()) {
            model.evaluate_constraints(primals, this->constraints, this->get_context(model));
            // check finiteness
            if (std::any_of(this->constraints.begin(), this->constraints.end(), invalid_value)) {
               throw FunctionEvaluationError();
            }
         }
         this->are_constraints_computed = true;
      }
   }

   void Evaluations::evaluate_objective_gradient(const Model& model, const Vector<double>& primals) {
      if (!this->is_objective_gradient_computed) {
         this->objective_gradient.fill(0.);
         model.evaluate_objective_gradient(primals, this->objective_gradient, this->get_context(model));
         // check finiteness
         if (std::any_of(this->objective_gradient.begin(), this->objective_gradient.end(), invalid_value)) {
            throw GradientEvaluationError();
         }
         this->is_objective_gradient_computed = true;
      }
   }

   void Evaluations::evaluate_jacobian(const Model& model, const Vector<double>& primals) {
      if (!this->is_jacobian_computed && 0 < model.number_constraints) {
         model.evaluate_jacobian(primals, this->jacobian_values.data(), this->get_context(model));
         // check finiteness
         if (std::any_of(this->jacobian_values.begin(), this->jacobian_values.end(), invalid_value)) {
            throw JacobianEvaluationError();
         }
         this->is_jacobian_computed = true;
      }
   }

   // y += J v, where J has dimensions (m, n), v has dimensions (n, 1), and y has dimensions (m, 1)
   void Evaluations::add_jacobian_vector_product(const Model& model, View<const double> vector, View<double> result) const {
      const auto& jacobian_row_indices = model.get_jacobian_row_indices();
      const auto& jacobian_column_indices = model.get_jacobian_column_indices();
      const size_t number_jacobian_nonzeros = jacobian_row_indices.size();
      for (size_t nonzero_index: Range(number_jacobian_nonzeros)) {
         const size_t constraint_index = static_cast<size_t>(jacobian_row_indices[nonzero_index]);
         const size_t variable_index = static_cast<size_t>(jacobian_column_indices[nonzero_index]);
         const double derivative = this->jacobian_values[nonzero_index];
         result[constraint_index] += derivative * vector[variable_index];
      }
   }

   // x += Jᵀv, where J has dimensions (m, n), v has dimensions (m, 1), and x has dimensions (n, 1)
   void Evaluations::add_jacobian_transposed_vector_product(const Model& model, View<const double> vector, View<double> result) const {
      const auto& jacobian_row_indices = model.get_jacobian_row_indices();
      const auto& jacobian_column_indices = model.get_jacobian_column_indices();
      const size_t number_jacobian_nonzeros = jacobian_row_indices.size();
      for (size_t nonzero_index: Range(number_jacobian_nonzeros)) {
         const size_t constraint_index = static_cast<size_t>(jacobian_row_indices[nonzero_index]);
         const size_t variable_index = static_cast<size_t>(jacobian_column_indices[nonzero_index]);
         const double derivative = this->jacobian_values[nonzero_index];
         result[variable_index] += derivative * vector[constraint_index];
      }
   }

   void Evaluations::reset() {
      this->is_objective_computed = false;
      this->are_constraints_computed = false;
      this->is_objective_gradient_computed = false;
      this->is_jacobian_computed = false;
   }
} // namespace
