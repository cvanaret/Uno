// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "Subproblem.hpp"
#include "NewtonSystem.hpp"
#include "ingredients/hessian_models/HessianModel.hpp"
#include "ingredients/inertia_correction_strategies/InertiaCorrectionStrategy.hpp"
#include "ingredients/subproblem_solvers/DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/subproblem_solvers/LowRankCorrection.hpp"
#include "ingredients/subproblem_solvers/SolverWorkspace.hpp"
#include "linear_algebra/Indexing.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"
#include "model/Model.hpp"
#include "optimization/Direction.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/Multipliers.hpp"
#include "tools/Logger.hpp"

namespace uno {
   Inertia BlockAugmentedMatrix::evaluate_inertia(const Subproblem& subproblem,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver) const {
      const Inertia base_inertia = linear_solver.get_inertia();
      if (this->low_rank_correction == nullptr) {
         return base_inertia;
      }
      if (linear_solver.matrix_is_singular()) {
         this->low_rank_correction->invalidate();
         return base_inertia;
      }
      this->low_rank_correction->update(subproblem, linear_solver);
      return this->low_rank_correction->get_inertia(base_inertia);
   }

   Subproblem::Subproblem(const OptimizationProblem& problem, HessianModel& hessian_model,
      InertiaCorrectionStrategy& inertia_correction_strategy):
         number_variables(problem.number_variables), number_constraints(problem.number_constraints),
         problem(problem), hessian_model(hessian_model),
         inertia_correction_strategy(inertia_correction_strategy) {
   }

   View<const uno_int> Subproblem::get_jacobian_row_indices() const {
      return this->problem.get_jacobian_row_indices();
   }

   View<const uno_int> Subproblem::get_jacobian_column_indices() const {
      return this->problem.get_jacobian_column_indices();
   }

   void Subproblem::compute_regularized_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices,
         uno_int solver_indexing) const {
      // sparsity of original Lagrangian Hessian
      this->problem.compute_hessian_sparsity(this->hessian_model, row_indices, column_indices, solver_indexing);

      // regularize the Hessian only if required (diagonal regularization)
      if (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) {
         size_t current_index = this->number_hessian_nonzeros();
         for (size_t variable_index: this->get_primal_regularization_variables()) {
            row_indices[current_index] = static_cast<uno_int>(variable_index) + solver_indexing;
            column_indices[current_index] = static_cast<uno_int>(variable_index) + solver_indexing;
            ++current_index;
         }
      }
   }

   // lower triangular part of the symmetric augmented matrix
   void Subproblem::compute_regularized_augmented_matrix_sparsity(View<uno_int> row_indices, View<uno_int> column_indices,
         uno_int solver_indexing) const {
      // sparsity of original Lagrangian Hessian in the (1, 1) block
      this->problem.compute_hessian_sparsity(this->hessian_model, row_indices, column_indices, solver_indexing);

      // primal inertia correction. This block is always allocated (even if not applicable - it may be used for computing
      // least-squares multipliers)
      size_t nonzero_index = this->number_hessian_nonzeros();
      for (size_t variable_index: Range(this->number_variables)) {
         row_indices[nonzero_index] = static_cast<uno_int>(variable_index) + solver_indexing;
         column_indices[nonzero_index] = static_cast<uno_int>(variable_index) + solver_indexing;
         ++nonzero_index;
      }

      // copy Jacobian of general constraints into the (2, 1) block
      const size_t number_jacobian_nonzeros = this->problem.number_jacobian_nonzeros();
      view(row_indices.data() + nonzero_index, 0, number_jacobian_nonzeros) = this->problem.get_jacobian_row_indices();
      view(column_indices.data() + nonzero_index, 0, number_jacobian_nonzeros) = this->problem.get_jacobian_column_indices();
      // add row offset
      const uno_int row_offset = static_cast<uno_int>(this->problem.number_variables);
      for (size_t k: Range(number_jacobian_nonzeros)) {
         row_indices[nonzero_index + k] += row_offset;
      }
      if (solver_indexing != Indexing::C_indexing) {
         for (size_t k: Range(number_jacobian_nonzeros)) {
            row_indices[nonzero_index + k] += solver_indexing;
            column_indices[nonzero_index + k] += solver_indexing;
         }
      }

      // dual inertia correction (if applicable)
      nonzero_index += number_jacobian_nonzeros;
      if (this->inertia_correction_strategy.performs_dual_regularization()) {
         for (size_t constraint_index: Range(this->number_constraints)) {
            const uno_int shifted_constraint_index = static_cast<uno_int>(this->number_variables + constraint_index);
            row_indices[nonzero_index] = shifted_constraint_index + solver_indexing;
            column_indices[nonzero_index] = shifted_constraint_index + solver_indexing;
            ++nonzero_index;
         }
      }
   }

   void Subproblem::evaluate_jacobian(const Iterate& current_iterate, View<double> jacobian_values, Evaluations& evaluations) const {
      this->problem.evaluate_jacobian(current_iterate.primals, jacobian_values, evaluations);
   }

   void Subproblem::evaluate_lagrangian_hessian(Statistics& statistics, const Iterate& current_iterate, View<double> hessian_values,
         Evaluations& evaluations) const {
      // evaluate the Lagrangian Hessian of the problem at the current primal-dual point
      this->problem.evaluate_lagrangian_hessian(statistics, this->hessian_model, current_iterate.primals, current_iterate.multipliers,
         hessian_values, evaluations);
   }

   void Subproblem::regularize_lagrangian_hessian(Statistics& statistics, View<double> hessian_values) const {
      // regularize the Hessian only if necessary
      if (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) {
         const Inertia problem_inertia = this->problem.get_inertia();
         const Inertia expected_inertia = {problem_inertia.positive, 0, problem_inertia.zero};
         if (expected_inertia.positive + expected_inertia.zero != this->number_variables) {
            throw std::runtime_error("Mismatch in expected inertia");
         }
         this->inertia_correction_strategy.regularize_hessian(statistics, *this, expected_inertia, hessian_values);
      }
   }

   void Subproblem::compute_hessian_vector_product(const Iterate& current_iterate, View<const double> x, View<const double> vector,
         View<double> result, Evaluations& evaluations) const {
      // unregularized Hessian-vector product
      this->problem.compute_hessian_vector_product(this->hessian_model, x, vector, current_iterate.multipliers, result, evaluations);

      // contribution of the regularization strategy (same variables as the explicit regularized Hessian)
      const double regularization_factor = this->inertia_correction_strategy.get_primal_regularization_factor();
      if (0. < regularization_factor) {
         for (size_t variable_index: this->get_primal_regularization_variables()) {
            result[variable_index] += regularization_factor*vector[variable_index];
         }
      }
   }

   bool Subproblem::requires_augmented_matrix_regularization() const {
      return (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) ||
         this->inertia_correction_strategy.performs_dual_regularization();
   }

   Inertia Subproblem::expected_augmented_matrix_inertia() const {
      const Inertia expected_inertia = this->problem.get_inertia();
      if (expected_inertia.positive + expected_inertia.negative + expected_inertia.zero !=
            this->number_variables + this->number_constraints) {
         throw std::runtime_error("Mismatch in expected inertia");
      }
      return expected_inertia;
   }

   void Subproblem::regularize_augmented_matrix(Statistics& statistics, double dual_regularization_parameter,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, BlockAugmentedMatrix block_augmented_matrix) const {
      // if regularization is required
      if (this->requires_augmented_matrix_regularization()) {
         const Inertia expected_inertia = this->expected_augmented_matrix_inertia();
         this->inertia_correction_strategy.regularize_augmented_matrix(statistics, *this, dual_regularization_parameter,
            expected_inertia, linear_solver, block_augmented_matrix, this->get_primal_regularization_variables());
      }
      else { // no regularization required
         block_augmented_matrix.primal_inertia_correction.fill(0.);
         block_augmented_matrix.dual_inertia_correction.fill(0.);
         linear_solver.do_numerical_factorization(false);
         block_augmented_matrix.evaluate_inertia(*this, linear_solver);
      }
   }

   bool Subproblem::regularize_singular_augmented_matrix(Statistics& statistics, double dual_regularization_parameter,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, BlockAugmentedMatrix block_augmented_matrix) const {
      if (this->requires_augmented_matrix_regularization()) {
         return this->inertia_correction_strategy.regularize_singular_augmented_matrix(statistics, *this,
            dual_regularization_parameter, this->expected_augmented_matrix_inertia(), linear_solver, block_augmented_matrix,
            this->get_primal_regularization_variables());
      }
      return false;
   }

   void Subproblem::refactorize_augmented_matrix(Statistics& statistics, double dual_regularization_parameter,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, BlockAugmentedMatrix block_augmented_matrix) const {
      if (this->requires_augmented_matrix_regularization()) {
         this->inertia_correction_strategy.refactorize_augmented_matrix(statistics, *this, dual_regularization_parameter,
            this->expected_augmented_matrix_inertia(), linear_solver, block_augmented_matrix,
            this->get_primal_regularization_variables());
      }
      else { // no regularization: the regularization blocks are already zero
         linear_solver.do_numerical_factorization(false);
         block_augmented_matrix.evaluate_inertia(*this, linear_solver);
      }
   }

   void Subproblem::assemble_primal_dual_direction(const Iterate& current_iterate, const NewtonSystem& newton_system,
         const Vector<double>& solution, Direction& direction) const {
      this->problem.assemble_primal_dual_direction(current_iterate, newton_system, solution, direction);
   }

   std::unique_ptr<NewtonSystem> Subproblem::create_newton_system() const {
      return this->problem.create_newton_system(this->hessian_model, this->inertia_correction_strategy.performs_dual_regularization());
   }

   BlockAugmentedMatrix Subproblem::compute_block_augmented_matrix(LinearSystem& linear_system) const {
      const size_t number_hessian_nonzeros = this->number_hessian_nonzeros();
      const size_t number_primal_inertia_correction_nonzeros = this->number_variables; // full block
      const size_t number_jacobian_nonzeros = this->number_jacobian_nonzeros();
      const size_t number_dual_inertia_correction_nonzeros = this->number_dual_inertia_correction_nonzeros();
      View hessian(linear_system.matrix_values.data(), number_hessian_nonzeros);
      View primal_inertia_correction(hessian.end(), number_primal_inertia_correction_nonzeros);
      View jacobian(primal_inertia_correction.end(), number_jacobian_nonzeros);
      View dual_inertia_correction(jacobian.end(), number_dual_inertia_correction_nonzeros);
      return {hessian, primal_inertia_correction, jacobian, dual_inertia_correction};
   }

   void Subproblem::set_variables_bounds(const Iterate& current_iterate, std::vector<double>& subproblem_variables_lower_bounds,
         std::vector<double>& subproblem_variables_upper_bounds, double trust_region_radius) const {
      const auto& variables_lower_bounds = this->problem.get_variables_lower_bounds();
      const auto& variables_upper_bounds = this->problem.get_variables_upper_bounds();
      // bounds of original variables intersected with trust region
      for (size_t variable_index: Range(this->problem.get_number_original_variables())) {
         subproblem_variables_lower_bounds[variable_index] = std::max(-trust_region_radius,
            variables_lower_bounds[variable_index] - current_iterate.primals[variable_index]);
         subproblem_variables_upper_bounds[variable_index] = std::min(trust_region_radius,
            variables_upper_bounds[variable_index] - current_iterate.primals[variable_index]);
      }
      // bounds of additional variables (no trust region!)
      for (size_t variable_index: Range(this->problem.get_number_original_variables(), this->problem.number_variables)) {
         subproblem_variables_lower_bounds[variable_index] = variables_lower_bounds[variable_index] - current_iterate.primals[variable_index];
         subproblem_variables_upper_bounds[variable_index] = variables_upper_bounds[variable_index] - current_iterate.primals[variable_index];
      }
   }

   bool Subproblem::is_hessian_positive_definite() const {
      return this->hessian_model.is_positive_definite();
   }

   bool Subproblem::has_hessian_operator() const {
      return this->hessian_model.has_hessian_operator();
   }

   bool Subproblem::has_hessian_matrix() const {
      return this->hessian_model.has_hessian_matrix();
   }

   // two sources of curvature: the problem and the regularization strategy
   bool Subproblem::has_curvature() const {
      // the problem may have some curvature
      if (this->problem.has_curvature(this->hessian_model)) {
         return true;
      }
      else {
         // otherwise, the regularization strategy may introduce curvature
         if (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) {
            return (0 < this->problem.get_primal_regularization_variables().size());
         }
         return false;
      }
   }

   bool Subproblem::has_inequality_constraints() const {
      return this->problem.has_inequality_constraints();
   }

   bool Subproblem::has_bound_constraints() const {
      return this->problem.has_bound_constraints();
   }

   bool Subproblem::performs_primal_regularization() const {
      return this->inertia_correction_strategy.performs_primal_regularization();
   }

   bool Subproblem::performs_dual_regularization() const {
      return this->inertia_correction_strategy.performs_dual_regularization();
   }

   Range<> Subproblem::get_primal_regularization_variables() const {
      if (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) {
         return this->problem.get_primal_regularization_variables();
      }
      return Range(0);
   }

   size_t Subproblem::number_jacobian_nonzeros() const {
      return this->problem.number_jacobian_nonzeros();
   }

   size_t Subproblem::number_hessian_nonzeros() const {
      return this->problem.number_hessian_nonzeros(this->hessian_model);
   }

   size_t Subproblem::number_regularized_hessian_nonzeros() const {
      size_t number_nonzeros = this->number_hessian_nonzeros();
      if (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) {
         number_nonzeros += this->get_primal_regularization_variables().size();
      }
      return number_nonzeros;
   }

   size_t Subproblem::number_primal_inertia_correction_nonzeros() const {
      if (!this->hessian_model.is_positive_definite() && this->performs_primal_regularization()) {
         return this->get_primal_regularization_variables().size();
      }
      return 0;
   }

   size_t Subproblem::number_dual_inertia_correction_nonzeros() const {
      if (this->performs_dual_regularization()) {
         return this->number_constraints;
      }
      return 0;
   }

   double Subproblem::dual_regularization_factor() const {
      return this->problem.dual_regularization_factor();
   }

   // predicted reductions

   PredictedReductionModels Subproblem::build_predicted_reduction_model(const Iterate& current_iterate, const Direction& direction,
         Norm norm, Evaluations& current_evaluations, const SolverWorkspace& solver_workspace) const {
      const double hessian_quadratic_form = solver_workspace.compute_hessian_quadratic_form(*this, current_iterate, direction.primals,
         current_evaluations);
      return {
         this->problem.build_predicted_infeasibility_reduction(current_iterate, direction.primals, norm, current_evaluations),
         this->problem.build_predicted_objective_reduction(current_iterate, direction.primals, current_evaluations, hessian_quadratic_form),
         this->problem.build_predicted_auxiliary_reduction(current_iterate, direction.primals)
      };
   }
} // namespace
