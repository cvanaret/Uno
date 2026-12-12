// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_AMPLMODEL_H
#define UNO_AMPLMODEL_H

#include <memory>
#include <vector>
#include "model/Model.hpp"
#include "linear_algebra/Vector.hpp"
#include "optimization/OptimizationStatus.hpp"
#include "optimization/ProblemType.hpp"
#include "optimization/SolutionStatus.hpp"
#include "symbolic/CollectionAdapter.hpp"
#include "symbolic/IntegerRange.hpp"
#include "tools/NumberModelEvaluations.hpp"
// include AMPL Solver Library (ASL)
extern "C" {
#include <asl_pfgh.h>
#include <getstub.h>
}

namespace uno {
   // forward declaration
   class Result;

   // frees an ASL instance
   struct ASLDeleter {
      void operator()(ASL* asl) const {
         ASL_free(&asl);
      }
   };
   using ASLPointer = std::unique_ptr<ASL, ASLDeleter>;

   // AMPL model evaluated with the classic ASL. The ASL object is a single evaluation workspace, shared by the evaluation
   // contexts (which have no state of their own): each evaluation makes the ASL hold the evaluated point (see AMPLModel.cpp)
   class AMPLModel: public Model {
   public:
      explicit AMPLModel(const std::string& file_name);
      ~AMPLModel() override;

      static constexpr double lagrangian_sign_convention{-1.};

      [[nodiscard]] ProblemType get_problem_type() const override;

      // availability of linear operators
      [[nodiscard]] bool has_jacobian_operator() const override;
      [[nodiscard]] bool has_jacobian_transposed_operator() const override;
      [[nodiscard]] bool has_hessian_operator() const override;
      [[nodiscard]] bool has_hessian_matrix() const override;

      // function evaluations
      [[nodiscard]] double evaluate_objective(EvaluationContext& /*context*/, const Vector<double>& x) const override;
      void evaluate_constraints(EvaluationContext& /*context*/, const Vector<double>& x, Vector<double>& constraints) const override;

      // dense objective gradient
      void evaluate_objective_gradient(EvaluationContext& /*context*/, const Vector<double>& x, Vector<double>& gradient) const override;

      // structures of Jacobian and Hessian
      [[nodiscard]] View<const uno_int> get_jacobian_row_indices() const override;
      [[nodiscard]] View<const uno_int> get_jacobian_column_indices() const override;
      void compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const override;

      // numerical evaluations of Jacobian and Hessian
      void evaluate_jacobian(EvaluationContext& /*context*/, const Vector<double>& x, double* jacobian_values) const override;
      void evaluate_lagrangian_hessian(EvaluationContext& /*context*/, const Vector<double>& x, double objective_multiplier,
         const Vector<double>& multipliers, View<double> hessian_values) const override;

      // linear operators for Jacobian-, Jacobian^T-, and Hessian-vector products
      void compute_jacobian_vector_product(EvaluationContext& /*context*/, const double* x, const double* vector,
         double* result) const override;
      void compute_jacobian_transposed_vector_product(EvaluationContext& /*context*/, const double* x, const double* vector,
         double* result) const override;
      void compute_hessian_vector_product(EvaluationContext& /*context*/, View<const double> x, View<const double> vector,
         double objective_multiplier, const Vector<double>& multipliers, View<double> result) const override;

      [[nodiscard]] const std::vector<double>& get_variables_lower_bounds() const override;
      [[nodiscard]] const std::vector<double>& get_variables_upper_bounds() const override;

      [[nodiscard]] const std::vector<double>& get_constraints_lower_bounds() const override;
      [[nodiscard]] const std::vector<double>& get_constraints_upper_bounds() const override;
      [[nodiscard]] const std::vector<size_t>& get_equality_constraints() const override;
      [[nodiscard]] const std::vector<size_t>& get_inequality_constraints() const override;
      [[nodiscard]] const Collection<size_t>& get_linear_constraints() const override;
      [[nodiscard]] const Collection<size_t>& get_nonlinear_constraints() const override;

      void initial_primal_point(Vector<double>& x) const override;
      void initial_dual_point(Vector<double>& multipliers) const override;
      void postprocess_solution(Iterate& iterate, Evaluations& evaluations) const override;

      void write_solution_to_file(Result& result) const;
      void write_failure_to_file(const std::string& message) const;
      [[nodiscard]] static int ampl_solve_code(OptimizationStatus optimization_status, SolutionStatus solution_status);

      [[nodiscard]] size_t number_jacobian_nonzeros() const override;
      [[nodiscard]] size_t number_hessian_nonzeros() const override;

      [[nodiscard]] size_t number_model_objective_evaluations() const override;
      [[nodiscard]] size_t number_model_constraints_evaluations() const override;
      [[nodiscard]] size_t number_model_objective_gradient_evaluations() const override;
      [[nodiscard]] size_t number_model_jacobian_evaluations() const override;
      [[nodiscard]] size_t number_model_hessian_evaluations() const override;
      void reset_number_evaluations() const override;

   private:
      // private constructor to pass the dimensions to the Model base constructor. It owns the ASL (freed if the
      // construction fails)
      AMPLModel(const std::string& file_name, ASLPointer asl);

      // the ASL functions take a non-const ASL (internal state not seen by the user)
      const ASLPointer asl; /*!< Instance of the AMPL Solver Library class */
      // weights of the objectives in the Lagrangian Hessian (the first objective is minimized, the others are ignored).
      // Empty for a feasibility problem (no objective)
      mutable std::vector<double> objective_weights;
      const size_t number_asl_hessian_nonzeros; /*!< Number of nonzero elements in the Hessian */

      // bounds
      std::vector<double> variables_lower_bounds;
      std::vector<double> variables_upper_bounds;
      std::vector<double> constraints_lower_bounds;
      std::vector<double> constraints_upper_bounds;

      // sparsity
      Vector<uno_int> jacobian_row_indices;
      Vector<uno_int> jacobian_column_indices;

      // lists of variables and constraints
      const IntegerRange linear_constraints;
      const IntegerRange nonlinear_constraints;
      const ProblemType problem_type;
      std::vector<size_t> equality_constraints{};
      std::vector<size_t> inequality_constraints{};
      Vector<size_t> fixed_variables;

      mutable NumberModelEvaluations number_model_evaluations{};

      void compute_jacobian_sparsity();
      [[nodiscard]] size_t compute_lagrangian_hessian_sparsity() const;
      [[nodiscard]] ProblemType determine_problem_type() const;
      [[nodiscard]] double* weighted_objectives(double objective_multiplier) const;
   };
} // namespace

#endif // UNO_AMPLMODEL_H
