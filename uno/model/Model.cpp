// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include <utility>
#include "Model.hpp"
#include "linear_algebra/Norm.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "symbolic/ScalarMultiple.hpp"
#include "tools/Infinity.hpp"
#include "tools/Logger.hpp"

namespace uno {
   // abstract Problem class
   Model::Model(std::string name, size_t number_variables, size_t number_constraints, double optimization_sense,
            double lagrangian_sign_convention, uno_int base_indexing) :
         name(std::move(name)), number_variables(number_variables), number_constraints(number_constraints),
         optimization_sense(optimization_sense), lagrangian_sign_convention(lagrangian_sign_convention),
         base_indexing(base_indexing) {
   }

   std::unique_ptr<EvaluationContext> Model::create_evaluation_context() const {
      return std::make_unique<EvaluationContext>();
   }

   bool Model::has_inequality_constraints() const {
      const auto& constraints_lower_bounds = this->get_constraints_lower_bounds();
      const auto& constraints_upper_bounds = this->get_constraints_upper_bounds();
      for (size_t constraint_index: Range(this->number_constraints)) {
         if (constraints_lower_bounds[constraint_index] < constraints_upper_bounds[constraint_index]) {
            return true;
         }
      }
      return false;
   }

   bool Model::has_bound_constraints() const {
      const auto& variables_lower_bounds = this->get_variables_lower_bounds();
      const auto& variables_upper_bounds = this->get_variables_upper_bounds();
      if (std::any_of(variables_lower_bounds.begin(), variables_lower_bounds.end(), is_finite) ||
            std::any_of(variables_upper_bounds.begin(), variables_upper_bounds.end(), is_finite)) {
         return true;
      }
      return false;
   }

   static bool is_nonzero(const Vector<double>& vector) {
      return std::any_of(vector.begin(), vector.end(), [](double x) {
         return x != 0.;
      });
   }

   // Lagrangian gradient ρ ∇f(x_k) - ∇c(x_k) y_k - z_k
   void Model::evaluate_lagrangian_gradient(const Vector<double>& primals, const Vector<double>& constraint_multipliers,
         const Vector<double>& lower_bound_multipliers, const Vector<double>& upper_bound_multipliers, double objective_multiplier,
         Evaluations& evaluations, View<double> lagrangian_gradient) const {
      lagrangian_gradient.fill(0.);

      // -∇f(x_k)
      if (objective_multiplier != 0.) {
         evaluations.evaluate_objective_gradient(*this, primals);
         view(lagrangian_gradient, 0, this->number_variables) = -objective_multiplier * evaluations.objective_gradient;
      }

      // ∇c(x_k) λ_k
      if (0 < this->number_constraints && is_nonzero(constraint_multipliers)) {
         evaluations.evaluate_jacobian(*this, primals);
         evaluations.add_jacobian_transposed_vector_product(*this, constraint_multipliers.view(), lagrangian_gradient);
      }

      // ∇f(x_k) - ∇c(x_k) λ_k
      lagrangian_gradient.scale(-1.);

      // z_k
      view(lagrangian_gradient, 0, this->number_variables) -= view(lower_bound_multipliers, 0, this->number_variables);
      view(lagrangian_gradient, 0, this->number_variables) -= view(upper_bound_multipliers, 0, this->number_variables);
   }

   void Model::project_onto_variable_bounds(Vector<double>& x) const {
      const auto& variables_lower_bounds = this->get_variables_lower_bounds();
      const auto& variables_upper_bounds = this->get_variables_upper_bounds();
      for (size_t variable_index: Range(this->number_variables)) {
         x[variable_index] = std::max(std::min(x[variable_index], variables_upper_bounds[variable_index]),
            variables_lower_bounds[variable_index]);
      }
   }

   bool Model::is_constrained() const {
      return (0 < this->number_constraints);
   }

   // individual constraint violation
   double Model::constraint_violation(double constraint_value, double lower_bound, double upper_bound) const {
      const double lower_bound_violation = std::max(0., lower_bound - constraint_value);
      const double upper_bound_violation = std::max(0., constraint_value - upper_bound);
      return std::max(lower_bound_violation, upper_bound_violation);
   }

   double Model::complementarity_error(const Vector<double>& primals, const Vector<double>& constraints,
         const Multipliers& multipliers, Norm residual_norm) const {
      // bound constraints
      const auto& variables_lower_bounds = this->get_variables_lower_bounds();
      const auto& variables_upper_bounds = this->get_variables_upper_bounds();
      const auto variable_lower_bound_complementarity = [&](size_t variable_index) {
         if (is_finite(variables_lower_bounds[variable_index])) {
            return multipliers.lower_bounds[variable_index] * (primals[variable_index] - variables_lower_bounds[variable_index]);
         }
         return 0.;
      };
      const auto variable_upper_bound_complementarity = [&](size_t variable_index) {
         if (is_finite(variables_upper_bounds[variable_index])) {
            return multipliers.upper_bounds[variable_index] * (primals[variable_index] - variables_upper_bounds[variable_index]);
         }
         return 0.;
      };

      // inequality constraints
      const auto& constraints_lower_bounds = this->get_constraints_lower_bounds();
      const auto& constraints_upper_bounds = this->get_constraints_upper_bounds();
      const auto constraint_complementarity = [&](size_t constraint_index) {
         // free constraint: no complementarity pair, the multiplier must vanish
         if (is_infinite(constraints_lower_bounds[constraint_index]) && is_infinite(constraints_upper_bounds[constraint_index])) {
            return multipliers.constraints[constraint_index];
         }
         // if constraint is one-sided, pick that bound
         else if (is_finite(constraints_lower_bounds[constraint_index]) && is_infinite(constraints_upper_bounds[constraint_index])) {
            return multipliers.constraints[constraint_index] * (constraints[constraint_index] - constraints_lower_bounds[constraint_index]);
         }
         else if (is_finite(constraints_upper_bounds[constraint_index]) && is_infinite(constraints_lower_bounds[constraint_index])) {
            return multipliers.constraints[constraint_index] * (constraints[constraint_index] - constraints_upper_bounds[constraint_index]);
         }
         // otherwise, the constraint has both a lower and an upper bound. The sign of the multipliers determines the
         // complementarity pair
         else if (0. < multipliers.constraints[constraint_index]) { // lower bound
            return multipliers.constraints[constraint_index] * (constraints[constraint_index] - constraints_lower_bounds[constraint_index]);
         }
         else if (multipliers.constraints[constraint_index] < 0.) { // upper bound
            return multipliers.constraints[constraint_index] * (constraints[constraint_index] - constraints_upper_bounds[constraint_index]);
         }
         return 0.;
      };
      return norm(residual_norm,
         // variable complementarity
         Range(this->number_variables), variable_lower_bound_complementarity,
         Range(this->number_variables), variable_upper_bound_complementarity,
         //constraint complementarity
         this->get_inequality_constraints(), constraint_complementarity
      );
   }

   void Model::partition_constraints(std::vector<size_t>& equality_constraints, std::vector<size_t>& inequality_constraints) const {
      equality_constraints.reserve(this->number_constraints);
      inequality_constraints.reserve(this->number_constraints);

      const auto& constraints_lower_bounds = this->get_constraints_lower_bounds();
      const auto& constraints_upper_bounds = this->get_constraints_upper_bounds();
      for (size_t constraint_index: Range(this->number_constraints)) {
         if (constraints_lower_bounds[constraint_index] == constraints_upper_bounds[constraint_index]) {
            equality_constraints.emplace_back(constraint_index);
         }
         else if (is_infinite(constraints_lower_bounds[constraint_index]) && is_infinite(constraints_upper_bounds[constraint_index])) {
            WARNING << "Constraint c" << constraint_index << " has no bounds\n";
            // count the constraint as inequality to avoid reindexing of the constraints
            inequality_constraints.emplace_back(constraint_index);
         }
         else {
            inequality_constraints.emplace_back(constraint_index);
         }
      }
   }

   double Model::unscaled_objective(double scaled_objective) const {
      return scaled_objective; // identity
   }

   double Model::unscaled_stationarity(double scaled_stationarity) const {
      return scaled_stationarity; // identity
   }

   double Model::unscaled_complementarity(double scaled_complementarity) const {
      return scaled_complementarity;  // identity
   }

   double Model::removed_constraints_violation(Norm /*residual_norm*/) const {
      return 0.; // no constraint removed
   }

   double Model::unscaled_primal_infeasibility(double scaled_primal_infeasibility, const Vector<double>& /*scaled_constraints*/,
         Norm /*residual_norm*/) const {
      return scaled_primal_infeasibility; // identity
   }
} // namespace