// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_LBFGSHESSIAN_H
#define UNO_LBFGSHESSIAN_H

#include <vector>
#include "DirectQuasiNewtonHessian.hpp"

namespace uno {
   // express the Hessian approximation at iteration k by a low-rank update:
   // Bk = B0 - U Uᵀ + V Vᵀ
   // where
   // B0 = δ I
   // V = Yk Dk^(-1/2)
   // M = δ Skᵀ Sk + Lk Dk⁻¹ Lkᵀ = J Jᵀ
   // U = (δ Sk + Yk Dk⁻¹ Lkᵀ) J⁻ᵀ
   // Sk, Yk, Lk, Dk are expressed in chronological order (slot 0 oldest, last slot newest): Lk is the strictly lower
   // triangular part of Skᵀ Yk in that order. When the memory is full, the oldest entry is physically shifted out so
   // that the slot order always matches the chronological order (see shift_memory_entries).
   class LBFGSHessian: public DirectQuasiNewtonHessian {
   public:
      LBFGSHessian(const Model& model, double objective_multiplier, const Options& options);
      ~LBFGSHessian() override = default;

      [[nodiscard]] bool is_positive_definite() const override;

      void initialize_statistics(Statistics& statistics) const override;
      void notify_trial_iterate(Statistics& statistics, const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) override;

      void compute_hessian_vector_product(View<const double> x, View<const double> vector, double objective_multiplier,
         const Vector<double>& constraint_multipliers, View<double> result, Evaluations& evaluations) override;

      // functions that can be called by WoodburyCorrection
      [[nodiscard]] size_t get_correction_rank() const override;
      [[nodiscard]] View<const double> get_correction_column(size_t column_index) const override;
      [[nodiscard]] double get_correction_column_scaling(size_t column_index) const override;
      void add_correction_matrix_vector_product(View<const double> vector, View<double> result,
         View<double> coefficients) const override;

   protected:
      DenseMatrix<double> L; // strictly lower triangular
      std::vector<double> D; // diagonal
      std::vector<double> invsqrt_D; // diagonal
      DenseMatrix<double> L_invsqrt_D; // strictly lower triangular
      DenseMatrix<double> M;
      std::vector<double> M_diagonal; // diagonal of M before its Cholesky factorization
      // Hessian representation: Bk = B0 - U Uᵀ + V Vᵀ where B0 = δ I
      DenseMatrix<double> U;
      DenseMatrix<double> V;
      Vector<double> product_coefficients;
      size_t consecutive_skips{0};
      // whether δ was ever computed from an accepted pair (otherwise, it is still its initial value)
      bool delta_estimated{false};
      const size_t max_skips_before_reset;
      // Powell damping (Procedure 18.2 in Nocedal & Wright): when sᵀy < damping_threshold sᵀBs, y is replaced by
      // θ y + (1 - θ) B s with θ such that sᵀy = damping_threshold sᵀBs > 0 (0: no damping)
      const double damping_threshold;
      Vector<double> Bs; // B s for the damping

      // result = B vector
      void multiply(View<const double> vector, View<double> result);
      void shift_memory_entries() override;
      void recompute_hessian_representation() override;
      [[nodiscard]] bool compute_compact_representation();
      void drop_oldest_memory_entry();
      [[nodiscard]] double compute_delta() const;
      [[nodiscard]] double compute_reset_delta(double sTy) const;
      // damp the candidate pair (Powell); returns the (possibly damped) sᵀy
      [[nodiscard]] double damp_candidate_pair(double sTy);
   };
} // namespace

#endif // UNO_LBFGSHESSIAN_H
