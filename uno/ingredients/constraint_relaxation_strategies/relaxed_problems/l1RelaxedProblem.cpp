// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "l1RelaxedProblem.hpp"
#include "ingredients/hessian_models/HessianModel.hpp"
#include "linear_algebra/View.hpp"
#include "model/Model.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "symbolic/ScalarMultiple.hpp"
#include "tools/Infinity.hpp"
#include "tools/Logger.hpp"

namespace uno {
   l1RelaxedProblem::l1RelaxedProblem(const Model& model, double objective_multiplier, double constraint_violation_coefficient,
         bool relax_linear_constraints, bool use_proximal_term, double residual_scaling_threshold):
      // call delegating constructor
      l1RelaxedProblem(model, ElasticVariables::generate(model, relax_linear_constraints), objective_multiplier,
         constraint_violation_coefficient, use_proximal_term, residual_scaling_threshold) {
   }

   // delegating constructor
   l1RelaxedProblem::l1RelaxedProblem(const Model& model, ElasticVariables&& elastic_variables, double objective_multiplier,
            double constraint_violation_coefficient, bool use_proximal_term, double residual_scaling_threshold):
         OptimizationProblem(model, model.number_variables + elastic_variables.size(), model.number_constraints,
            residual_scaling_threshold),
         constraint_violation_coefficient(constraint_violation_coefficient),
         elastic_variables(std::move(elastic_variables)),
         number_elastic_variables(this->elastic_variables.size()),
         objective_multiplier(objective_multiplier),
         use_proximal_term(use_proximal_term),
         variables_lower_bounds(this->number_variables, 0.),
         variables_upper_bounds(this->number_variables, Inf),
         jacobian_row_indices(this->model.number_jacobian_nonzeros() + this->elastic_variables.size()),
         jacobian_column_indices(this->model.number_jacobian_nonzeros() + this->elastic_variables.size()),
         constraints_buffer(this->number_constraints) {
      // copy the original variables. The elastic variables have bounds [0, inf)
      view(this->variables_lower_bounds, 0, model.number_variables) = model.get_variables_lower_bounds();
      view(this->variables_upper_bounds, 0, model.number_variables) = model.get_variables_upper_bounds();

      // proximal term
      if (this->use_proximal_term) {
         this->proximal_center.resize(this->model.number_variables);
      }

      // create the Jacobian sparsity
      const size_t number_model_jacobian_nonzeros = this->model.number_jacobian_nonzeros();
      view(this->jacobian_row_indices, 0, number_model_jacobian_nonzeros) = this->model.get_jacobian_row_indices();
      view(this->jacobian_column_indices, 0, number_model_jacobian_nonzeros) = this->model.get_jacobian_column_indices();
      // add the contribution of the elastic variables
      size_t nonzero_index = this->model.number_jacobian_nonzeros();
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         this->jacobian_row_indices[nonzero_index] = static_cast<uno_int>(constraint_index);
         this->jacobian_column_indices[nonzero_index] = static_cast<uno_int>(elastic_index);
         ++nonzero_index;
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         this->jacobian_row_indices[nonzero_index] = static_cast<uno_int>(constraint_index);
         this->jacobian_column_indices[nonzero_index] = static_cast<uno_int>(elastic_index);
         ++nonzero_index;
      }
   }

   double l1RelaxedProblem::get_objective_multiplier() const {
      return this->objective_multiplier;
   }

   bool l1RelaxedProblem::has_inequality_constraints() const {
      return this->model.has_inequality_constraints();
   }

   bool l1RelaxedProblem::has_bound_constraints() const {
      return true;
   }

   void l1RelaxedProblem::postprocess_solution(Iterate& iterate, Evaluations& evaluations) const {
      // remove the elastics
      iterate.set_dimensions(this->model.number_variables, this->model.number_constraints);

      this->model.postprocess_solution(iterate, evaluations);
   }

   void l1RelaxedProblem::set_proximal_coefficient(double new_proximal_coefficient) {
      this->proximal_coefficient = new_proximal_coefficient;
   }

   void l1RelaxedProblem::set_proximal_center(View<const double> point) {
      if (this->use_proximal_term) {
         assert(point.size() >= this->model.number_variables);
         this->proximal_center = view(point.data(), 0, this->model.number_variables);
      }
   }

   size_t l1RelaxedProblem::number_jacobian_nonzeros() const {
      return this->model.number_jacobian_nonzeros() + this->number_elastic_variables;
   }

   bool l1RelaxedProblem::has_curvature(const HessianModel& hessian_model) const {
      // the l1 relaxation does not introduce curvature
      return hessian_model.has_curvature();
   }

   size_t l1RelaxedProblem::number_hessian_nonzeros(const HessianModel& hessian_model) const {
      size_t number_nonzeros = hessian_model.number_nonzeros();
      // proximal contribution
      if (this->use_proximal_term) {
         number_nonzeros += this->model.number_variables;
      }
      return number_nonzeros;
   }

   View<const uno_int> l1RelaxedProblem::get_jacobian_row_indices() const {
      return this->jacobian_row_indices.view();
   }

   View<const uno_int> l1RelaxedProblem::get_jacobian_column_indices() const {
      return this->jacobian_column_indices.view();
   }

   void l1RelaxedProblem::compute_hessian_sparsity(const HessianModel& hessian_model, View<uno_int> row_indices,
         View<uno_int> column_indices, uno_int solver_indexing) const {
      hessian_model.compute_sparsity(row_indices, column_indices, solver_indexing);

      // diagonal proximal contribution
      if (this->use_proximal_term) {
         size_t current_index = hessian_model.number_nonzeros();
         for (size_t variable_index: Range(this->model.number_variables)) {
            row_indices[current_index] = static_cast<uno_int>(variable_index) + solver_indexing;
            column_indices[current_index] = static_cast<uno_int>(variable_index) + solver_indexing;
            ++current_index;
         }
      }
   }

   void l1RelaxedProblem::evaluate_constraints(const Iterate& iterate, View<double> constraints, Evaluations& evaluations) const {
      evaluations.evaluate_constraints(this->model, iterate.primals);
      // copy the constraints at the beginning of the "constraints" vector
      view(constraints, 0, this->number_constraints) = evaluations.constraints;
      view(constraints, this->number_constraints, constraints.size()).fill(0.);

      // add the contribution of the elastic variables
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         constraints[constraint_index] -= iterate.primals[elastic_index];
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         constraints[constraint_index] += iterate.primals[elastic_index];
      }
   }

   void l1RelaxedProblem::evaluate_objective_gradient(const Iterate& iterate, View<double> objective_gradient, Evaluations& evaluations) const {
      // scale nabla f(x) by rho
      if (this->objective_multiplier != 0.) {
         evaluations.evaluate_objective_gradient(this->model, iterate.primals);
         // copy the objective gradient at the beginning of the "objective_gradient" vector
         view(objective_gradient, 0, this->model.number_variables) = this->objective_multiplier * evaluations.objective_gradient;
         view(objective_gradient, this->model.number_variables, objective_gradient.size()).fill(0.);
      }
      else {
         objective_gradient.fill(0.);
      }

      // constraint violation (through elastic variables) contribution
      for (size_t elastic_index: Range(this->model.number_variables, this->number_variables)) {
         objective_gradient[elastic_index] = this->constraint_violation_coefficient;
      }

      // proximal contribution
      if (this->use_proximal_term && this->proximal_coefficient != 0.) {
         for (size_t variable_index: Range(this->model.number_variables)) {
            const double scaling = std::min(1., 1./std::abs(this->proximal_center[variable_index]));
            const double proximal_term = this->proximal_coefficient * scaling * scaling * (iterate.primals[variable_index] - this->proximal_center[variable_index]);
            objective_gradient[variable_index] += proximal_term;
         }
      }
   }

   void l1RelaxedProblem::evaluate_jacobian(const Vector<double>& primals, View<double> jacobian_values, Evaluations& evaluations) const {
      evaluations.evaluate_jacobian(this->model, primals);
      // copy the Jacobian at the beginning of the "jacobian_values" vector
      const size_t number_jacobian_nonzeros = this->model.number_jacobian_nonzeros();
      view(jacobian_values, 0, number_jacobian_nonzeros) = evaluations.jacobian_values;

      // add the contribution of the elastic variables
      const size_t end_positive = number_jacobian_nonzeros + this->elastic_variables.positive.size();
      const size_t end_negative = end_positive + this->elastic_variables.negative.size();
      view(jacobian_values, number_jacobian_nonzeros, end_positive).fill(-1.);
      view(jacobian_values, end_positive, end_negative).fill(1.);

      // zero out the rest
      view(jacobian_values, end_negative, jacobian_values.size()).fill(0.);
   }

   // Lagrangian gradient split in two parts: objective contribution and constraints' contribution
   void l1RelaxedProblem::evaluate_lagrangian_gradient(const Vector<double>& primals, const Vector<double>& constraint_multipliers,
         const Vector<double>& lower_bound_multipliers, const Vector<double>& upper_bound_multipliers, Evaluations& evaluations,
         View<double> lagrangian_gradient) const {
      lagrangian_gradient.fill(0.);

      // ∇c(x_k) λ_k
      evaluations.evaluate_jacobian(this->model, primals);
      evaluations.add_jacobian_transposed_vector_product(this->model, constraint_multipliers.view(),
         lagrangian_gradient);
      lagrangian_gradient.scale(-1.);

      // z_k
      for (size_t variable_index: Range(this->model.number_variables)) {
         lagrangian_gradient[variable_index] -= (lower_bound_multipliers[variable_index] + upper_bound_multipliers[variable_index]);
      }

      // ρ f(x_k)
      if (this->objective_multiplier != 0.) {
         evaluations.evaluate_objective_gradient(this->model, primals);
         view(lagrangian_gradient, 0, this->model.number_variables) += this->objective_multiplier * evaluations.objective_gradient;
      }

      // elastic variables
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         lagrangian_gradient[elastic_index] += this->constraint_violation_coefficient +
            constraint_multipliers[constraint_index] - lower_bound_multipliers[elastic_index];
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         lagrangian_gradient[elastic_index] += this->constraint_violation_coefficient -
            constraint_multipliers[constraint_index] - lower_bound_multipliers[elastic_index];
      }

      // proximal contribution
      if (this->use_proximal_term && this->proximal_coefficient != 0.) {
         for (size_t variable_index: Range(this->model.number_variables)) {
            const double scaling = std::min(1., 1./std::abs(this->proximal_center[variable_index]));
            const double proximal_term = this->proximal_coefficient * scaling * scaling;
            lagrangian_gradient[variable_index] += proximal_term * (primals[variable_index] - this->proximal_center[variable_index]);
         }
      }
   }

   void l1RelaxedProblem::evaluate_lagrangian_hessian(Statistics& statistics, HessianModel& hessian_model,
         const Vector<double>& primal_variables, const Multipliers& multipliers, View<double> hessian_values,
         Evaluations& evaluations) const {
      hessian_model.evaluate_hessian(statistics, primal_variables, this->get_objective_multiplier(), multipliers.constraints,
         hessian_values, evaluations);

      // proximal contribution
      const size_t number_hessian_nonzeros = hessian_model.number_nonzeros();
      size_t nonzero_index = number_hessian_nonzeros;
      if (this->use_proximal_term) {
         if (this->proximal_coefficient == 0.) {
            view(hessian_values.data(), number_hessian_nonzeros, number_hessian_nonzeros + this->model.number_variables).fill(0.);
         }
         else {
            for (size_t variable_index: Range(this->model.number_variables)) {
               const double scaling = std::min(1., 1./std::abs(this->proximal_center[variable_index]));
               const double proximal_term = this->proximal_coefficient * scaling * scaling;
               hessian_values[nonzero_index] = proximal_term;
               ++nonzero_index;
            }
         }
      }
   }

   void l1RelaxedProblem::add_jacobian_vector_product(View<const double> vector, View<double> result, const Evaluations& evaluations) const {
      evaluations.add_jacobian_vector_product(this->model, vector, result);

      // add the contribution of the elastic variables
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         result[constraint_index] -= vector[elastic_index];
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         result[constraint_index] += vector[elastic_index];
      }
   }

   void l1RelaxedProblem::add_jacobian_transposed_vector_product(View<const double> vector, View<double> result,
         const Evaluations& evaluations) const {
      evaluations.add_jacobian_transposed_vector_product(this->model, vector, result);

      // add the contribution of the elastic variables
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         result[elastic_index] -= vector[constraint_index];
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         result[elastic_index] += vector[constraint_index];
      }
   }

   void l1RelaxedProblem::compute_hessian_vector_product(HessianModel& hessian_model, View<const double> x, View<const double> vector,
         const Multipliers& multipliers, View<double> result, Evaluations& evaluations) const {
      hessian_model.compute_hessian_vector_product(x, vector, this->get_objective_multiplier(), multipliers.constraints, result,
         evaluations);

      // proximal contribution
      if (this->use_proximal_term && this->proximal_coefficient != 0.) {
         for (size_t variable_index: Range(this->model.number_variables)) {
            const double scaling = std::min(1., 1./std::abs(this->proximal_center[variable_index]));
            const double proximal_term = this->proximal_coefficient * scaling * scaling;
            result[variable_index] += proximal_term * vector[variable_index];
         }
      }
   }

   double l1RelaxedProblem::complementarity_error(const Vector<double>& primals, const Vector<double>& constraints,
         const Multipliers& multipliers, Norm residual_norm) const {
      // bound constraints
      const auto& variables_lower_bounds = this->model.get_variables_lower_bounds();
      const auto& variables_upper_bounds = this->model.get_variables_upper_bounds();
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

      // constraints
      const auto& constraints_lower_bounds = this->get_constraints_lower_bounds();
      const auto& constraints_upper_bounds = this->get_constraints_upper_bounds();
      const auto constraint_complementarity = [&](size_t constraint_index) {
         // violated constraints
         if (constraints[constraint_index] < constraints_lower_bounds[constraint_index]) {
            return (multipliers.constraints[constraint_index] - this->constraint_violation_coefficient) *
               (constraints[constraint_index] - constraints_lower_bounds[constraint_index]);
         }
         else if (constraints_upper_bounds[constraint_index] < constraints[constraint_index]) {
            return (multipliers.constraints[constraint_index] + this->constraint_violation_coefficient) *
               (constraints[constraint_index] - constraints_upper_bounds[constraint_index]);
         }
         // the constraint is satisfied
         // free constraint: no complementarity pair, the multiplier must vanish
         else if (is_infinite(constraints_lower_bounds[constraint_index]) && is_infinite(constraints_upper_bounds[constraint_index])) {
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
         Range(this->model.number_variables), variable_lower_bound_complementarity,
         Range(this->model.number_variables), variable_upper_bound_complementarity,
         Range(this->model.number_constraints), constraint_complementarity);
   }

   SolutionStatus l1RelaxedProblem::check_first_order_convergence(const Iterate& current_iterate, double primal_tolerance,
         double dual_tolerance) const {
      // evaluate termination conditions based on optimality conditions
      const bool primal_feasibility = (current_iterate.scaled_residuals.primal_infeasibility <= primal_tolerance);
      const bool feasibility_stationarity = (current_iterate.scaled_residuals.stationarity / current_iterate.scaled_residuals.stationarity_scaling <= dual_tolerance);
      const bool feasibility_complementarity = (current_iterate.scaled_residuals.complementarity / current_iterate.scaled_residuals.complementarity_scaling <= dual_tolerance);
      const bool no_trivial_duals = (dual_tolerance < norm_inf(current_iterate.multipliers.constraints));

      DEBUG << "\nTermination criteria for primal-dual tolerances = (" << primal_tolerance << ", " << dual_tolerance << "):\n";
      DEBUG << "Primal infeasibility: " << std::boolalpha << primal_feasibility << '\n';
      DEBUG << "Feasibility stationarity: " << std::boolalpha << feasibility_stationarity << '\n';
      DEBUG << "Feasibility complementarity: " << std::boolalpha << feasibility_complementarity << '\n';
      DEBUG << "Not all zero multipliers: " << std::boolalpha << no_trivial_duals << "\n\n";

      if (this->model.is_constrained() && !primal_feasibility && feasibility_stationarity && feasibility_complementarity
            && no_trivial_duals) {
         // no primal feasibility, stationary point of constraint violation
         return SolutionStatus::INFEASIBLE_STATIONARY_POINT;
      }
      return SolutionStatus::NOT_OPTIMAL;
   }

   const std::vector<double>& l1RelaxedProblem::get_variables_lower_bounds() const {
      return this->variables_lower_bounds;
   }

   const std::vector<double>& l1RelaxedProblem::get_variables_upper_bounds() const {
      return this->variables_upper_bounds;
   }

   const std::vector<double>& l1RelaxedProblem::get_constraints_lower_bounds() const {
      return this->model.get_constraints_lower_bounds();
   }

   const std::vector<double>& l1RelaxedProblem::get_constraints_upper_bounds() const {
      return this->model.get_constraints_upper_bounds();
   }

   const std::vector<size_t>& l1RelaxedProblem::get_equality_constraints() const {
      return this->model.get_equality_constraints();
   }

   const std::vector<size_t>& l1RelaxedProblem::get_inequality_constraints() const {
      return this->model.get_inequality_constraints();
   }

   Inertia l1RelaxedProblem::get_inertia() const {
      return {this->model.number_variables, this->number_constraints, this->elastic_variables.size()};
   }

   void l1RelaxedProblem::set_elastic_variable_values(const std::function<void(size_t, size_t, ElasticType)>&
         elastic_setting_function) const {
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         elastic_setting_function(constraint_index, elastic_index, ElasticType::POSITIVE); // Jacobian coefficient -1
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         elastic_setting_function(constraint_index, elastic_index, ElasticType::NEGATIVE); // Jacobian coefficient 1
      }
   }

   // progress measures

   void l1RelaxedProblem::set_infeasibility_measure(Iterate& iterate, Evaluations& evaluations, Norm /*norm*/) const {
      this->evaluate_constraints(iterate, this->constraints_buffer.view(), evaluations);
      iterate.progress.infeasibility = this->model.constraint_violation(this->constraints_buffer, Norm::L1);
   }

   // rho * sum(p + n)
   void l1RelaxedProblem::set_objective_measure(Iterate& iterate, Evaluations& /*evaluations*/) const {
      double objective_measure = 0.;
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         objective_measure += iterate.primals[elastic_index];
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         objective_measure += iterate.primals[elastic_index];
      }
      objective_measure *= this->constraint_violation_coefficient;
      iterate.progress.objective = [=](double /*objective_multiplier*/) {
         return objective_measure;
      };
   }

   void l1RelaxedProblem::set_auxiliary_measure(Iterate& iterate) const {
      iterate.progress.auxiliary = 0.;
      // form the proximal term: zeta/2 ||D_R (x - x_R)||^2
      if (this->use_proximal_term && this->proximal_coefficient != 0.) {
         double proximal_term = 0.;
         for (size_t variable_index: Range(this->model.number_variables)) {
            const double scaling = std::min(1., 1./std::abs(this->proximal_center[variable_index]));
            const double distance_to_center = iterate.primals[variable_index] - this->proximal_center[variable_index];
            proximal_term += scaling * scaling * distance_to_center * distance_to_center;
         }
         proximal_term *= (this->proximal_coefficient / 2.);
         iterate.progress.auxiliary = proximal_term;
      }
   }

   // predicted reductions

   PredictedInfeasibilityReduction l1RelaxedProblem::build_predicted_infeasibility_reduction(const Iterate& current_iterate,
         const Vector<double>& /*primal_direction*/, Norm /*norm*/, Evaluations& current_evaluations) const {
      // r = c(x) − p + n ; since JΔx − Δp + Δn = −r (KKT), pred(α) = α‖r‖₁
      this->evaluate_constraints(current_iterate, this->constraints_buffer.view(), current_evaluations);
      const double residual_violation = this->model.constraint_violation(this->constraints_buffer, Norm::L1);
      return [residual_violation](double step_length) {
         return step_length * residual_violation;
      };
   }

   PredictedObjectiveReduction l1RelaxedProblem::build_predicted_objective_reduction(const Iterate& /*current_iterate*/,
         const Vector<double>& primal_direction, Evaluations& /*current_evaluations*/, double hessian_quadratic_form) const {
      // −α ρ̄ Σ(Δp + Δn) − α²/2 dᵀHd: decrease of the model minimized by the restoration QP (H: Hessian of the Lagrangian of
      // the feasibility problem), as in OptimizationProblem. Currently independent of the objective multiplier; steer ρ
      // here later.
      double elastic_step_sum = 0.;
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.positive) {
         elastic_step_sum += primal_direction[elastic_index];
      }
      for (const auto [constraint_index, elastic_index]: this->elastic_variables.negative) {
         elastic_step_sum += primal_direction[elastic_index];
      }
      const double coefficient = this->constraint_violation_coefficient;
      return [elastic_step_sum, coefficient, hessian_quadratic_form](double step_length, double /*objective_multiplier*/,
            bool use_curvature_information) {
         double reduction = -step_length * coefficient * elastic_step_sum;
         if (use_curvature_information) {
            reduction -= step_length * step_length / 2. * hessian_quadratic_form;
         }
         return reduction;
      };
   }

   PredictedAuxiliaryReduction l1RelaxedProblem::build_predicted_auxiliary_reduction(const Iterate& current_iterate,
         const Vector<double>& primal_direction) const {
      // proximal directional derivative ζ D_R² (x − x_R)ᵀd, cached once (0 when the proximal term is off)
      double proximal_directional_derivative = 0.;
      if (this->use_proximal_term && this->proximal_coefficient != 0.) {
         for (size_t variable_index: Range(this->model.number_variables)) {
            const double scaling = std::min(1., 1./std::abs(this->proximal_center[variable_index]));
            const double distance_to_center = current_iterate.primals[variable_index] - this->proximal_center[variable_index];
            proximal_directional_derivative += scaling * scaling * distance_to_center * primal_direction[variable_index];
         }
      }
      const double coefficient = this->proximal_coefficient;
      return [proximal_directional_derivative, coefficient](double step_length) {
         return step_length * (-coefficient) * proximal_directional_derivative;
      };
   }
} // namespace