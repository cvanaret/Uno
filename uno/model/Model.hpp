// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_MODEL_H
#define UNO_MODEL_H

#include <memory>
#include <string>
#include <vector>
#include "EvaluationContext.hpp"
#include "linear_algebra/Norm.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/ProblemType.hpp"
#include "../interfaces/C/uno_int.h"

namespace uno {
   // forward declarations
   template <typename ElementType>
   class Collection;
   class Evaluations;
   class Iterate;
   class Multipliers;
   template <typename ElementType>
   class SparseVector;
   template <typename ElementType>
   class Vector;

   enum FunctionType {LINEAR, NONLINEAR};

   class Model {
   public:
      Model(std::string name, size_t number_variables, size_t number_constraints, double optimization_sense,
         double lagrangian_sign_convention, uno_int base_indexing);
      virtual ~Model() = default;

      const std::string name;
      const size_t number_variables; /*!< Number of variables */
      const size_t number_constraints; /*!< Number of constraints */
      const double optimization_sense; /*!< 1: minimization, -1: maximization */
      const double lagrangian_sign_convention;

      // whether the multipliers in the user's conventions (optimization sense and Lagrangian sign convention) have the
      // opposite sign of Uno's multipliers (minimization, Lagrangian f - y^T c): the mapping is its own inverse and
      // applies in both directions (initial multipliers, multipliers of the result and of the callbacks)
      [[nodiscard]] bool has_opposite_multiplier_signs() const {
         return 0. < this->optimization_sense * this->lagrangian_sign_convention;
      }
      const uno_int base_indexing; // 0 for C-style indexing, 1 for Fortran-style indexing

      [[nodiscard]] virtual ProblemType get_problem_type() const = 0;
      [[nodiscard]] bool has_inequality_constraints() const;
      [[nodiscard]] bool has_bound_constraints() const;

      // availability of linear operators
      [[nodiscard]] virtual bool has_jacobian_operator() const = 0;
      [[nodiscard]] virtual bool has_jacobian_transposed_operator() const = 0;
      [[nodiscard]] virtual bool has_hessian_operator() const = 0;
      [[nodiscard]] virtual bool has_hessian_matrix() const = 0;

      // evaluation context of a point (see EvaluationContext): the evaluations at a point are performed in its context.
      // The default context has no state
      [[nodiscard]] virtual std::unique_ptr<EvaluationContext> create_evaluation_context() const;

      // function evaluations
      [[nodiscard]] virtual double evaluate_objective(EvaluationContext& context, const Vector<double>& x) const = 0;
      virtual void evaluate_constraints(EvaluationContext& context, const Vector<double>& x, Vector<double>& constraints) const = 0;

      // dense objective gradient
      virtual void evaluate_objective_gradient(EvaluationContext& context, const Vector<double>& x, Vector<double>& gradient) const = 0;

      // sparsity patterns of Jacobian and Hessian
      [[nodiscard]] virtual View<const uno_int> get_jacobian_row_indices() const = 0;
      [[nodiscard]] virtual View<const uno_int> get_jacobian_column_indices() const = 0;
      virtual void compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const = 0;

      // numerical evaluations of Jacobian
      virtual void evaluate_jacobian(EvaluationContext& context, const Vector<double>& x, double* jacobian_values) const = 0;

      // numerical evaluations of Lagrangian gradient and Hessian
      void evaluate_lagrangian_gradient(const Vector<double>& primals, const Vector<double>& constraint_multipliers,
         const Vector<double>& lower_bound_multipliers, const Vector<double>& upper_bound_multipliers, double objective_multiplier,
         Evaluations& evaluations, View<double> lagrangian_gradient) const;
      virtual void evaluate_lagrangian_hessian(EvaluationContext& context, const Vector<double>& x, double objective_multiplier,
         const Vector<double>& multipliers, View<double> hessian_values) const = 0;

      // linear operators for Jacobian-, Jacobian^T-, and Hessian-vector products
      // here we use pointers, since the vector and the result may be provided by a low-level subproblem solver
      virtual void compute_jacobian_vector_product(EvaluationContext& context, const double* x, const double* vector,
         double* result) const = 0;
      virtual void compute_jacobian_transposed_vector_product(EvaluationContext& context, const double* x, const double* vector,
         double* result) const = 0;
      virtual void compute_hessian_vector_product(EvaluationContext& context, View<const double> x, View<const double> vector,
         double objective_multiplier, const Vector<double>& multipliers, View<double> result) const = 0;

      // purely virtual functions
      [[nodiscard]] virtual const std::vector<double>& get_variables_lower_bounds() const = 0;
      [[nodiscard]] virtual const std::vector<double>& get_variables_upper_bounds() const = 0;

      [[nodiscard]] virtual const std::vector<double>& get_constraints_lower_bounds() const = 0;
      [[nodiscard]] virtual const std::vector<double>& get_constraints_upper_bounds() const = 0;
      [[nodiscard]] virtual const std::vector<size_t>& get_equality_constraints() const = 0;
      [[nodiscard]] virtual const std::vector<size_t>& get_inequality_constraints() const = 0;
      [[nodiscard]] virtual const Collection<size_t>& get_linear_constraints() const = 0;
      [[nodiscard]] virtual const Collection<size_t>& get_nonlinear_constraints() const = 0;

      virtual void initial_primal_point(Vector<double>& x) const = 0;
      virtual void initial_dual_point(Vector<double>& multipliers) const = 0;
      // maps a primal-dual iterate back to the space of the original model. Called on the final iterate, and on copies
      // of the accepted iterates when user callbacks are set
      virtual void postprocess_solution(Iterate& iterate, Evaluations& evaluations) const = 0;

      [[nodiscard]] virtual size_t number_jacobian_nonzeros() const = 0;
      [[nodiscard]] virtual size_t number_hessian_nonzeros() const = 0;

      [[nodiscard]] virtual size_t number_model_objective_evaluations() const = 0;
      [[nodiscard]] virtual size_t number_model_constraints_evaluations() const = 0;
      [[nodiscard]] virtual size_t number_model_objective_gradient_evaluations() const = 0;
      [[nodiscard]] virtual size_t number_model_jacobian_evaluations() const = 0;
      [[nodiscard]] virtual size_t number_model_hessian_evaluations() const = 0;
      virtual void reset_number_evaluations() const = 0;

      // auxiliary functions
      void project_onto_variable_bounds(Vector<double>& x) const;
      [[nodiscard]] bool is_constrained() const;

      // constraint violation
      [[nodiscard]] virtual double constraint_violation(double constraint_value, double lower_bound, double upper_bound) const;
      template <typename Array>
      double constraint_violation(const Array& constraints, Norm residual_norm) const;

      // violation of the constraints removed by a reduction of the model (e.g. the constraints of fixed variables only).
      // It is constant and is part of the primal infeasibility of the model
      [[nodiscard]] virtual double removed_constraints_violation(Norm residual_norm) const;

      [[nodiscard]] double complementarity_error(const Vector<double>& primals, const Vector<double>& constraints,
         const Multipliers& multipliers, Norm residual_norm) const;

      void partition_constraints(std::vector<size_t>& equality_constraints, std::vector<size_t>& inequality_constraints) const;

      [[nodiscard]] virtual double unscaled_objective(double scaled_objective) const;
      [[nodiscard]] virtual double unscaled_stationarity(double scaled_stationarity) const;
      [[nodiscard]] virtual double unscaled_complementarity(double scaled_complementarity) const;
      [[nodiscard]] virtual double unscaled_primal_infeasibility(double scaled_primal_infeasibility,
         const Vector<double>& scaled_constraints, Norm residual_norm) const;
   };

   // compute ||c||
   template <typename Array>
   double Model::constraint_violation(const Array& constraints, Norm residual_norm) const {
      const auto& lower_bounds = this->get_constraints_lower_bounds();
      const auto& upper_bounds = this->get_constraints_upper_bounds();
      // dematerialized vector
      const auto constraint_violation = [&](size_t constraint_index) {
         return this->constraint_violation(constraints[constraint_index], lower_bounds[constraint_index],
            upper_bounds[constraint_index]);
      };
      return norm(residual_norm, Range(constraints.size()), constraint_violation);
   }
} // namespace

#endif // UNO_MODEL_H