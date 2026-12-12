// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_BOUNDRELAXEDMODEL_H
#define UNO_BOUNDRELAXEDMODEL_H

#include "Model.hpp"
#include "linear_algebra/Vector.hpp"

namespace uno {
   // forward declaration
   class Options;

   class BoundRelaxedModel: public Model {
   public:
      BoundRelaxedModel(const Model& original_model, const Options& options);

      [[nodiscard]] ProblemType get_problem_type() const override {
         return this->model.get_problem_type();
      }

      // the contexts are those of the original model
      [[nodiscard]] std::unique_ptr<EvaluationContext> create_evaluation_context() const override {
         return this->model.create_evaluation_context();
      }

      // availability of linear operators
      [[nodiscard]] bool has_jacobian_operator() const override {
         return this->model.has_jacobian_operator();
      }

      [[nodiscard]] bool has_jacobian_transposed_operator() const override {
         return this->model.has_jacobian_transposed_operator();
      }

      [[nodiscard]] bool has_hessian_operator() const override {
         return this->model.has_hessian_operator();
      }

      [[nodiscard]] bool has_hessian_matrix() const override {
         return this->model.has_hessian_matrix();
      }

      // function evaluations
      [[nodiscard]] double evaluate_objective(EvaluationContext& context, const Vector<double>& x) const override {
         return this->model.evaluate_objective(context, x);
      }

      void evaluate_constraints(EvaluationContext& context, const Vector<double>& x, Vector<double>& constraints) const override {
         this->model.evaluate_constraints(context, x, constraints);
      }

      // dense objective gradient
      void evaluate_objective_gradient(EvaluationContext& context, const Vector<double>& x, Vector<double>& gradient) const override {
         this->model.evaluate_objective_gradient(context, x, gradient);
      }

      // sparsity patterns of Jacobian and Hessian
      [[nodiscard]] View<const uno_int> get_jacobian_row_indices() const override {
         return this->model.get_jacobian_row_indices();
      }

      [[nodiscard]] View<const uno_int> get_jacobian_column_indices() const override {
         return this->model.get_jacobian_column_indices();
      }

      void compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const override {
         this->model.compute_hessian_sparsity(row_indices, column_indices, solver_indexing);
      }

      void evaluate_jacobian(EvaluationContext& context, const Vector<double>& x, double* jacobian_values) const override {
         this->model.evaluate_jacobian(context, x, jacobian_values);
      }

      void evaluate_lagrangian_hessian(EvaluationContext& context, const Vector<double>& x, double objective_multiplier,
            const Vector<double>& multipliers, View<double> hessian_values) const override {
         this->model.evaluate_lagrangian_hessian(context, x, objective_multiplier, multipliers, hessian_values);
      }

      void compute_jacobian_vector_product(EvaluationContext& context, const double* x, const double* vector,
            double* result) const override {
         this->model.compute_jacobian_vector_product(context, x, vector, result);
      }

      void compute_jacobian_transposed_vector_product(EvaluationContext& context, const double* x, const double* vector,
            double* result) const override {
         this->model.compute_jacobian_transposed_vector_product(context, x, vector, result);
      }

      void compute_hessian_vector_product(EvaluationContext& context, View<const double> x, View<const double> vector,
            double objective_multiplier, const Vector<double>& multipliers, View<double> result) const override {
         this->model.compute_hessian_vector_product(context, x, vector, objective_multiplier, multipliers, result);
      }

      // only these two functions are redefined
      [[nodiscard]] const std::vector<double>& get_variables_lower_bounds() const override {
         return this->relaxed_variables_lower_bounds;
      }

      [[nodiscard]] const std::vector<double>& get_variables_upper_bounds() const override {
         return this->relaxed_variables_upper_bounds;
      }

      [[nodiscard]] const std::vector<double>& get_constraints_lower_bounds() const override {
         return this->relaxed_constraints_lower_bounds;
      }

      [[nodiscard]] const std::vector<double>& get_constraints_upper_bounds() const override {
         return this->relaxed_constraints_upper_bounds;
      }

      [[nodiscard]] const std::vector<size_t>& get_equality_constraints() const override { return this->model.get_equality_constraints(); }
      [[nodiscard]] const std::vector<size_t>& get_inequality_constraints() const override { return this->model.get_inequality_constraints(); }
      [[nodiscard]] const Collection<size_t>& get_linear_constraints() const override { return this->model.get_linear_constraints(); }
      [[nodiscard]] const Collection<size_t>& get_nonlinear_constraints() const override { return this->model.get_nonlinear_constraints(); }

      void initial_primal_point(Vector<double>& x) const override { this->model.initial_primal_point(x); }
      void initial_dual_point(Vector<double>& multipliers) const override { this->model.initial_dual_point(multipliers); }
      void postprocess_solution(Iterate& iterate, Evaluations& evaluations) const override {
         this->model.postprocess_solution(iterate, evaluations);
      }

      [[nodiscard]] size_t number_jacobian_nonzeros() const override { return this->model.number_jacobian_nonzeros(); }
      [[nodiscard]] size_t number_hessian_nonzeros() const override { return this->model.number_hessian_nonzeros(); }

      [[nodiscard]] size_t number_model_objective_evaluations() const override {
         return this->model.number_model_objective_evaluations();
      }

      [[nodiscard]] size_t number_model_constraints_evaluations() const override {
         return this->model.number_model_constraints_evaluations();
      }

      [[nodiscard]] size_t number_model_objective_gradient_evaluations() const override {
         return this->model.number_model_objective_gradient_evaluations();
      }

      [[nodiscard]] size_t number_model_jacobian_evaluations() const override {
         return this->model.number_model_jacobian_evaluations();
      }

      [[nodiscard]] size_t number_model_hessian_evaluations() const override {
         return this->model.number_model_hessian_evaluations();
      }

      void reset_number_evaluations() const override {
         this->model.reset_number_evaluations();
      }

      [[nodiscard]] double unscaled_objective(double objective_value) const override {
         return this->model.unscaled_objective(objective_value);
      }

      [[nodiscard]] double unscaled_stationarity(double scaled_stationarity) const override {
         return this->model.unscaled_stationarity(scaled_stationarity);
      }

      [[nodiscard]] double unscaled_complementarity(double scaled_complementarity) const override {
         return this->model.unscaled_complementarity(scaled_complementarity);
      }

      [[nodiscard]] double removed_constraints_violation(Norm residual_norm) const override {
         return this->model.removed_constraints_violation(residual_norm);
      }

      [[nodiscard]] double unscaled_primal_infeasibility(double scaled_primal_infeasibility,
            const Vector<double>& scaled_constraints, Norm residual_norm) const override {
         return this->model.unscaled_primal_infeasibility(scaled_primal_infeasibility, scaled_constraints, residual_norm);
      }

   private:
      const Model& model;
      const double relaxation_factor;
      const double constraint_violation_tolerance;
      std::vector<double> relaxed_variables_lower_bounds;
      std::vector<double> relaxed_variables_upper_bounds;
      std::vector<double> relaxed_constraints_lower_bounds;
      std::vector<double> relaxed_constraints_upper_bounds;

      [[nodiscard]] double bound_relaxation(double bound) const;
   };
} // namespace

#endif // UNO_BOUNDRELAXEDMODEL_H