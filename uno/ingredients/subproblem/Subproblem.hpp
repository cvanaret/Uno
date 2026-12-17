// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_SUBPROBLEM_H
#define UNO_SUBPROBLEM_H

#include <memory>
#include "ingredients/inertia_correction_strategies/Inertia.hpp"
#include "ingredients/globalization_strategies/PredictedReductionModels.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/OptimizationProblem.hpp"

namespace uno {
   // forward declarations
   template <typename ElementType>
   class DirectSymmetricIndefiniteLinearSolver;
   class SolverWorkspace;
   class HessianModel;
   class Inertia;
   class InertiaCorrectionStrategy;
   class Iterate;
   class LinearSystem;
   class Model;
   class NewtonSystem;
   class Statistics;
   class Subproblem;
   class WoodburyCorrection;

   struct BlockAugmentedMatrix {
      View<double> hessian;
      View<double> primal_inertia_correction;
      View<double> jacobian;
      View<double> dual_inertia_correction;
      // The correction is owned by EQPSolver and outlives this matrix view.
      WoodburyCorrection* low_rank_correction{nullptr};

      Inertia evaluate_inertia(const Subproblem& subproblem,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver) const;
   };

   class Subproblem {
   public:
      const size_t number_variables, number_constraints;

      Subproblem(const OptimizationProblem& problem, HessianModel& hessian_model, InertiaCorrectionStrategy& inertia_correction_strategy);

      // sparsity patterns
      [[nodiscard]] View<const uno_int> get_jacobian_row_indices() const;
      [[nodiscard]] View<const uno_int> get_jacobian_column_indices() const;
      void compute_regularized_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const;
      void compute_regularized_augmented_matrix_sparsity(View<uno_int> row_indices, View<uno_int> column_indices,
         uno_int solver_indexing) const;

      void evaluate_jacobian(const Iterate& current_iterate, View<double> jacobian_values, Evaluations& evaluations) const;

      // regularized Hessian
      void evaluate_lagrangian_hessian(Statistics& statistics, const Iterate& current_iterate, View<double> hessian_values,
         Evaluations& evaluations) const;
      void regularize_lagrangian_hessian(Statistics& statistics, View<double> hessian_values) const;
      void compute_hessian_vector_product(const Iterate& current_iterate, View<const double> x, View<const double> vector,
         View<double> result, Evaluations& evaluations) const;

      // augmented system
      void regularize_augmented_matrix(Statistics& statistics, double dual_regularization_parameter,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, BlockAugmentedMatrix block_augmented_matrix) const;
      // the factorized augmented matrix is deemed singular: returns false if it cannot be regularized further
      [[nodiscard]] bool regularize_singular_augmented_matrix(Statistics& statistics, double dual_regularization_parameter,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, BlockAugmentedMatrix block_augmented_matrix) const;
      // refactorize the augmented matrix with the current regularization (e.g. after the pivoting tolerance of the linear
      // solver was increased); the inertia is checked again and the regularization increased if needed
      void refactorize_augmented_matrix(Statistics& statistics, double dual_regularization_parameter,
         DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, BlockAugmentedMatrix block_augmented_matrix) const;
      void assemble_primal_dual_direction(const Iterate& current_iterate, const NewtonSystem& newton_system, const Vector<double>& solution,
         Direction& direction) const;
      [[nodiscard]] BlockAugmentedMatrix compute_block_augmented_matrix(LinearSystem& linear_system) const;
      // symbolic Newton system of the problem, with the regularization blocks of the inertia correction strategy
      [[nodiscard]] std::unique_ptr<NewtonSystem> create_newton_system() const;

      // variables bounds
      void set_variables_bounds(const Iterate& current_iterate, std::vector<double>& variables_lower_bounds, std::vector<double>& variables_upper_bounds,
         double trust_region_radius) const;

      // constraints bounds
      template <typename Array>
      void set_constraints_bounds(Array& constraints_lower_bounds, Array& constraints_upper_bounds,
         Vector<double>& constraints) const;

      [[nodiscard]] bool is_hessian_positive_definite() const;
      [[nodiscard]] bool has_hessian_operator() const;
      [[nodiscard]] bool has_hessian_matrix() const;
      [[nodiscard]] bool has_curvature() const;
      [[nodiscard]] bool has_inequality_constraints() const;
      [[nodiscard]] bool has_bound_constraints() const;

      [[nodiscard]] bool performs_primal_regularization() const;
      [[nodiscard]] bool performs_dual_regularization() const;

      [[nodiscard]] Range<> get_primal_regularization_variables() const;

      [[nodiscard]] size_t number_jacobian_nonzeros() const;
      [[nodiscard]] size_t number_hessian_nonzeros() const;
      [[nodiscard]] size_t number_regularized_hessian_nonzeros() const;
      [[nodiscard]] size_t number_primal_inertia_correction_nonzeros() const;
      [[nodiscard]] size_t number_dual_inertia_correction_nonzeros() const;

      [[nodiscard]] double dual_regularization_factor() const;

      // local models of progress measures
      [[nodiscard]] PredictedReductionModels build_predicted_reduction_model(const Iterate& current_iterate,
         const Direction& direction, Norm norm, Evaluations& current_evaluations, const SolverWorkspace& solver_workspace) const;

      const OptimizationProblem& problem;

   protected:
      HessianModel& hessian_model;
      InertiaCorrectionStrategy& inertia_correction_strategy;

      [[nodiscard]] bool requires_augmented_matrix_regularization() const;
      [[nodiscard]] Inertia expected_augmented_matrix_inertia() const;
   };

   template <typename Array>
   void Subproblem::set_constraints_bounds(Array& constraints_lower_bounds, Array& constraints_upper_bounds,
         Vector<double>& constraints) const {
      view(constraints_lower_bounds, 0, this->number_constraints) = this->problem.get_constraints_lower_bounds() - constraints;
      view(constraints_upper_bounds, 0, this->number_constraints) = this->problem.get_constraints_upper_bounds() - constraints;
   }
} // namespace

#endif // UNO_SUBPROBLEM_H