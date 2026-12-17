// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_DIRECTQUASINEWTONHESSIAN_H
#define UNO_DIRECTQUASINEWTONHESSIAN_H

#include "../QuasiNewtonHessian.hpp"
#include "linear_algebra/DenseMatrix.hpp"

namespace uno {
   class DirectQuasiNewtonHessian: public QuasiNewtonHessian {
   public:
      DirectQuasiNewtonHessian(const std::string_view name, const Model& model, double objective_multiplier, const Options& options);
      ~DirectQuasiNewtonHessian() override = default;

      [[nodiscard]] bool has_hessian_operator() const override;
      [[nodiscard]] bool has_hessian_matrix() const override;
      [[nodiscard]] bool has_curvature() const override;
      [[nodiscard]] size_t number_nonzeros() const override;
      void compute_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const override;

      void evaluate_hessian(Statistics& statistics, const Vector<double>& primal_variables, double objective_multiplier,
         const Vector<double>& constraint_multipliers, View<double> hessian_values, Evaluations& evaluations) override;

      // functions that can be called by WoodburyEQPSolver
      [[nodiscard]] virtual size_t get_correction_rank() const = 0;
      [[nodiscard]] virtual View<const double> get_correction_column(size_t column_index) const = 0;
      // coefficient c_i of the rank-one term c_i u_i u_iᵀ of column u_i: the Hessian approximation is
      // B = δ I + sum_i c_i u_i u_iᵀ (WoodburyCorrection relies on this convention)
      [[nodiscard]] virtual double get_correction_column_scaling(size_t column_index) const = 0;

      // Add E C Eᵀ vector using the current representation, without recomputing it or adding δ I.
      // Only the original primal entries are read/written. The views may overlap; coefficients must not overlap
      // either view and must hold at least get_correction_rank() entries. The caller owns the workspace.
      virtual void add_correction_matrix_vector_product(View<const double> vector, View<double> result,
         View<double> coefficients) const;
   };
} // namespace

#endif // UNO_DIRECTQUASINEWTONHESSIAN_H
