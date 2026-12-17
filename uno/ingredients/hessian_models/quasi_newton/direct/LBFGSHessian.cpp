// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "LBFGSHessian.hpp"
#include "model/Model.hpp"
#include "options/Options.hpp"
#include "linear_algebra/BLAS.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/Iterate.hpp"
#include "symbolic/Inverse.hpp"
#include "symbolic/Multiplication.hpp"
#include "symbolic/Range.hpp"
#include "symbolic/ScalarMultiple.hpp"
#include "symbolic/Sum.hpp"
#include "symbolic/Transpose.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"

namespace uno {
   LBFGSHessian::LBFGSHessian(const Model& model, double objective_multiplier, const Options& options):
         DirectQuasiNewtonHessian("L-BFGS", model, objective_multiplier, options),
         // matrices
         L(this->memory_size, this->memory_size),
         D(this->memory_size),
         invsqrt_D(this->memory_size),
         L_invsqrt_D(this->memory_size, this->memory_size),
         M(this->memory_size, this->memory_size),
         M_diagonal(this->memory_size),
         U(this->model.number_variables, this->memory_size),
         V(this->model.number_variables, this->memory_size),
         product_coefficients(2 * this->memory_size),
         max_skips_before_reset(options.get_unsigned_int("LBFGS_max_skips_before_reset")),
         damping_threshold(options.get_double("LBFGS_damping_threshold")),
         Bs(0 < this->damping_threshold ? this->model.number_variables : 0) {
      if (!(0. <= this->damping_threshold && this->damping_threshold < 1.)) {
         throw std::runtime_error("The option LBFGS_damping_threshold should be in [0, 1)");
      }
   }

   bool LBFGSHessian::is_positive_definite() const {
      return true;
   }

   void LBFGSHessian::initialize_statistics(Statistics& statistics) const {
      statistics.add_column("|BFGS|", Statistics::double_width - 2, 2, /* is_extended = */ true);
      statistics.set("|BFGS|", this->number_entries_in_memory);
   }

   void LBFGSHessian::notify_trial_iterate(Statistics& statistics, const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      // compute the candidate pair (s, y) WITHOUT modifying the memory yet, so that a skipped update is a true no-op
      this->compute_candidate_pair(current_iterate, trial_iterate, current_evaluations, trial_evaluations);

      // Powell damping: the Lagrangian Hessian is generally indefinite (in particular in barrier methods, where the
      // curvature of the bound constraints is carried by the exact barrier term, not by the L-BFGS approximation).
      // Without damping, the updates with negative curvature are skipped and the memory is repeatedly reset
      const double sTy = this->damp_candidate_pair(dot(this->latest_s, this->latest_y));

      // safeguard: skip the update if the pair is not finite or if dot(sk, yk) is too small relative to ||sk|| ||yk||
      // (a non-finite pair committed to the memory would poison every subsequent product)
      if (!this->is_candidate_pair_acceptable(sTy)) {
         DEBUG << "The (s, y) pair is not finite or dot(sk, yk) is too small, skipping the update\n";
         ++this->consecutive_skips;
         if (this->consecutive_skips >= this->max_skips_before_reset) {
            // reset the limited memory
            DEBUG << "Update was skipped " << this->max_skips_before_reset << " consecutive times, resetting the limited memory\n";
            this->number_entries_in_memory = 0;
            this->consecutive_skips = 0;
            this->delta = this->compute_reset_delta(sTy);
            DEBUG << "Identity multiple after the reset: " << this->delta << '\n';
            // nothing to recompute: an empty memory yields Bk = δ I
            this->hessian_recomputation_required = false;
         }
         // a skip that does not reset leaves the memory (and therefore the current representation) unchanged
      }
      else {
         DEBUG << "Update is valid\n";
         this->consecutive_skips = 0;
         // append the candidate pair as the newest memory entry. If the memory is full, the oldest entry is physically
         // shifted out (commit_memory_entry -> shift_memory_entries) so that the slots stay in chronological order.
         const size_t newest = this->commit_memory_entry();
         this->D[newest] = sTy;
         // compute the new (last) row of L: L(newest, j) = s_newest · y_j for j < newest. No column update is needed:
         // the newest pair only contributes lower-triangular interactions, which all lie in this last row.
         for (size_t column_index: Range(newest)) {
            this->L.entry(newest, column_index) = dot(this->S.column(newest), this->Y.column(column_index));
         }
         // notify_accepted_iterate is called at the end of a major iteration. Since we don't know yet whether the Hessian
         // approximation will be used, we delay the recomputation of the factored representation to its next use.
         this->hessian_recomputation_required = true;
      }
      statistics.set("|BFGS|", this->number_entries_in_memory);
   }

   // Hessian-vector product where the Hessian approximation is Bk = B0 - U Uᵀ + V Vᵀ and B0 = δ I
   // Bk v = (B0 - U Uᵀ + V Vᵀ) v = δ v - U (Uᵀ v) + V (Vᵀ v)
   void LBFGSHessian::compute_hessian_vector_product(View<const double> /*x*/, View<const double> vector, double objective_multiplier,
         const Vector<double>& /*constraint_multipliers*/, View<double> result, Evaluations& /*evaluations*/) {
      if (objective_multiplier != this->fixed_objective_multiplier) {
         throw std::runtime_error("The quasi-Newton Hessian model was initialized with a different objective multiplier");
      }
      this->multiply(vector, result);
   }

   // result = B vector
   void LBFGSHessian::multiply(View<const double> vector, View<double> result) {
      // recompute the Hessian representation if the limited memory was updated
      if (this->hessian_recomputation_required) {
         this->recompute_hessian_representation();
         this->hessian_recomputation_required = false;
      }

      // diagonal contribution δ I
      for (size_t variable_index: Range(this->model.number_variables)) {
         result[variable_index] = this->delta * vector[variable_index];
      }

      this->add_correction_matrix_vector_product(vector, result, this->product_coefficients.view());
   }

   void LBFGSHessian::add_correction_matrix_vector_product(View<const double> vector, View<double> result,
         View<double> coefficients) const {
      const size_t n = this->model.number_variables;
      const size_t m = this->number_entries_in_memory;
      assert(2 * m <= coefficients.size());
      assert(n <= vector.size() && n <= result.size());
      if (m == 0) return;

      double* const U_coefficients = coefficients.data();
      double* const V_coefficients = coefficients.data() + m;
      // Both projections must precede the output updates because vector and result may overlap.
      blas2::matrix_vector_product('T', n, m, 1., this->U.data(), this->U.leading_dimension, vector.data(), 0., U_coefficients);
      blas2::matrix_vector_product('T', n, m, 1., this->V.data(), this->V.leading_dimension, vector.data(), 0., V_coefficients);
      blas2::matrix_vector_product('N', n, m, -1., this->U.data(), this->U.leading_dimension, U_coefficients, 1., result.data());
      blas2::matrix_vector_product('N', n, m, 1., this->V.data(), this->V.leading_dimension, V_coefficients, 1., result.data());
   }

   size_t LBFGSHessian::get_correction_rank() const {
      return 2 * this->number_entries_in_memory;
   }

   // get a column of (U V)
   View<const double> LBFGSHessian::get_correction_column(size_t column_index) const {
      if (column_index < this->number_entries_in_memory) {
         return this->U.column(column_index);
      }
      else {
         return this->V.column(column_index - this->number_entries_in_memory);
      }
   }

   // get the scaling of a given column (-1 for U, +1 for V)
   double LBFGSHessian::get_correction_column_scaling(size_t column_index) const {
      if (column_index < this->number_entries_in_memory) {
         return -1.;
      }
      else {
         return 1.;
      }
   }

   // protected member functions

   void LBFGSHessian::shift_memory_entries() {
      // shift the memory entries S and Y (drop the oldest, slot 0)
      QuasiNewtonHessian::shift_memory_entries();
      // shift the incrementally maintained cached quantities accordingly: the diagonal D and the strictly lower
      // triangular L. The scalings invsqrt_D, L_invsqrt_D and V are not shifted; they are recomputed from scratch in
      // recompute_hessian_representation.
      for (size_t slot: Range(this->memory_size - 1)) {
         this->D[slot] = this->D[slot + 1];
      }
      this->shift_lower_triangle(this->L, false); // L is strictly lower triangular (no diagonal)
   }

   void LBFGSHessian::recompute_hessian_representation() {
      assert(0 < this->number_entries_in_memory);

      /* update the initial Hessian approximation δ I (from the newest entry, which is never dropped below) */
      this->delta = this->compute_delta();
      this->delta_estimated = true;
      DEBUG << "Initial identity multiple: " << this->delta << "\n";

      // M = L D⁻¹ Lᵀ + δ Sᵀ S is positive definite in exact arithmetic when S has full column rank, but is (numerically)
      // singular when the columns of S are (nearly) linearly dependent, e.g. when the memory size exceeds the number of
      // variables. In that case, the oldest entries are dropped until the Cholesky factorization of M succeeds
      while (!this->compute_compact_representation()) {
         DEBUG << "The Cholesky factorization of M failed, dropping the oldest entry of the limited memory\n";
         this->drop_oldest_memory_entry();
         if (this->number_entries_in_memory == 0) {
            // an empty memory yields Bk = δ I
            return;
         }
      }
   }

   // compute the matrices V and U of the compact representation from the current memory. Returns false if the
   // Cholesky factorization of M fails (the representation is then invalid)
   bool LBFGSHessian::compute_compact_representation() {
      DEBUG << "\n*** Recomputing the Hessian representation with " << this->number_entries_in_memory << " entries\n";
      // some matrices were allocated with the maximum memory size. We will work with submatrices instead (of size
      // this->number_entries_in_memory, not this->memory_size)
      const auto Sk = this->S.submatrix(this->model.number_variables, this->number_entries_in_memory);
      const auto L_invsqrt_Dk = this->L_invsqrt_D.submatrix(this->number_entries_in_memory, this->number_entries_in_memory);
      auto Mk = this->M.submatrix(this->number_entries_in_memory, this->number_entries_in_memory);

      /* recompute the diagonal scaling invsqrt_D = D^{-1/2} */
      for (size_t index: Range(this->number_entries_in_memory)) {
         this->invsqrt_D[index] = 1./std::sqrt(this->D[index]);
      }

      /* recompute L_invsqrt_D = L D^{-1/2} (strictly lower triangular) from the chronological L.
       * L is maintained incrementally (one new row per accepted update, shifted on wraparound); the diagonal and upper
       * triangle stay zero, so M = L_invsqrt_D L_invsqrt_Dᵀ is correct. */
      for (size_t row_index: Range(this->number_entries_in_memory)) {
         for (size_t column_index: Range(row_index)) {
            this->L_invsqrt_D.entry(row_index, column_index) = this->invsqrt_D[column_index] * this->L.entry(row_index, column_index);
         }
      }
      DEBUG3 << "> L: " << this->L;
      DEBUG3 << "> L_invsqrt_D: " << this->L_invsqrt_D;

      /* recompute V = Y D^{-1/2} */
      for (size_t index: Range(this->number_entries_in_memory)) {
         this->V.column(index) = this->invsqrt_D[index] * this->Y.column(index);
      }

      /* form M = L D⁻¹ Lᵀ + Sᵀ B0 S = L_invsqrt_D L_invsqrt_Dᵀ + δ Sᵀ S */
      Mk = L_invsqrt_Dk * transpose(L_invsqrt_Dk);
      Mk += this->delta * (transpose(Sk) * Sk);
      DEBUG3 << "> M: " << this->M;

      /* compute the Cholesky factor J of M = J Jᵀ */
      for (size_t index: Range(this->number_entries_in_memory)) {
         this->M_diagonal[index] = this->M.entry(index, index);
      }
      const bool success = Mk.compute_cholesky_factorization(); // J overwrites M
      DEBUG << "Cholesky success: " << success << '\n';
      if (!success) {
         return false;
      }
      // the k-th pivot J_kk² = M_kk - Σ_{j<k} J_kj² is computed by cancellation. If it is not significantly larger than
      // the rounding error on M_kk, the pivot is dominated by rounding errors (its sign and value depend on the floating-
      // point environment, e.g. fused multiply-adds) and M is numerically singular: the factorization is rejected
      constexpr double relative_pivot_tolerance = 1e4 * std::numeric_limits<double>::epsilon();
      for (size_t index: Range(this->number_entries_in_memory)) {
         const double pivot = this->M.entry(index, index); // J overwrites M
         if (!std::isfinite(pivot) || pivot * pivot <= relative_pivot_tolerance * this->M_diagonal[index]) {
            DEBUG << "The Cholesky pivot " << index << " is dominated by rounding errors\n";
            return false;
         }
      }
      DEBUG3 << "> J: " << this->M;

      /* form U = (δ S + Y D⁻¹ Lᵀ) J⁻ᵀ = (δ S + V L_invsqrt_Dᵀ) J⁻ᵀ */
      const auto Jk = this->M.submatrix(this->number_entries_in_memory, this->number_entries_in_memory); // J overwrites M
      auto Uk = this->U.submatrix(this->model.number_variables, this->number_entries_in_memory);
      const auto Vk = this->V.submatrix(this->model.number_variables, this->number_entries_in_memory);
      Uk = Sk;
      Uk = this->delta * Uk + Vk * transpose(L_invsqrt_Dk);
      Uk *= transpose(inverse(lower_triangular(Jk)));
      DEBUG3 << "> U: " << this->U;
      DEBUG3 << "> V: " << this->V << '\n';
      // note: the newest entry already lives at slot (number_entries_in_memory - 1); there is no circular index to advance
      return true;
   }

   // drop the oldest entry (slot 0) of a (possibly partially filled) memory
   void LBFGSHessian::drop_oldest_memory_entry() {
      assert(0 < this->number_entries_in_memory);
      // shift_memory_entries shifts all the slots; the slots beyond the valid entries are never read
      this->shift_memory_entries();
      --this->number_entries_in_memory;
   }

   // Powell damping (Procedure 18.2 in Nocedal & Wright): if sᵀy < η sᵀBs (η = damping_threshold) where B is the
   // current approximation, y is replaced by r = θ y + (1 - θ) B s with θ = (1 - η) sᵀBs / (sᵀBs - sᵀy) in (0, 1), so
   // that sᵀr = η sᵀBs > 0. Since B is positive definite, the damped pair always has positive curvature. A non-finite
   // pair is left untouched (it is rejected by the safeguard)
   double LBFGSHessian::damp_candidate_pair(double sTy) {
      if (this->damping_threshold == 0. || !std::isfinite(sTy)) {
         return sTy;
      }
      this->multiply(this->latest_s.view(), this->Bs.view());
      const double sBs = dot(this->latest_s, this->Bs);
      if (!std::isfinite(sBs) || sBs <= 0. || this->damping_threshold * sBs <= sTy) {
         return sTy;
      }
      const double theta = (1. - this->damping_threshold) * sBs / (sBs - sTy);
      DEBUG << "Damping the L-BFGS update: sᵀy = " << sTy << ", sᵀBs = " << sBs << ", θ = " << theta << '\n';
      for (size_t variable_index: Range(this->model.number_variables)) {
         this->latest_y[variable_index] = theta * this->latest_y[variable_index] + (1. - theta) * this->Bs[variable_index];
      }
      return dot(this->latest_s, this->latest_y);
   }

   // δ of the initial approximation Bk = δ I after a reset of the memory. The latest (rejected) pair carries the only
   // up-to-date curvature information along s, whose magnitude is |sᵀy| / sᵀs:
   // - if no pair was ever accepted, δ is still its arbitrary initial value: the magnitude is the only scale information;
   // - negligible curvature along s (|cos(s, y)| ≤ ε^(1/4), i.e. y nearly orthogonal to s), e.g. bilinear terms whose
   //   other factor sits at a bound: δ is lowered to the magnitude (down to its lower bound), instead of freezing at a
   //   stale value that dictates the step lengths for as long as the updates are skipped;
   // - genuine negative curvature: it says nothing about the positive curvature that Bk models, and δ (estimated from
   //   accepted pairs) is kept. Raising δ stiffens Bk and shortens the steps, lowering it lengthens the steps where the
   //   problem is nonconvex.
   // The threshold ε^(1/4) lies halfway (on a log scale) between the tolerance √ε of the acceptance test and 1.
   // Bk stays positive definite and bounded (δ is safeguarded), as the global convergence theory requires. A non-finite
   // pair carries no information: δ is unchanged
   double LBFGSHessian::compute_reset_delta(double sTy) const {
      const double sTs = dot(this->latest_s, this->latest_s);
      const double norm_y = norm_2(this->latest_y);
      const double norm_product = std::sqrt(sTs) * norm_y;
      if (!std::isfinite(sTy) || !std::isfinite(norm_product) || sTs == 0.) {
         return this->delta;
      }
      const double curvature_magnitude = std::max(this->delta_lower_bound, std::min(this->delta_upper_bound, std::abs(sTy)/sTs));
      if (!this->delta_estimated) {
         return curvature_magnitude;
      }
      const double negligible_curvature_threshold = std::sqrt(std::sqrt(std::numeric_limits<double>::epsilon()));
      if (std::abs(sTy) <= negligible_curvature_threshold * norm_product) {
         return std::min(this->delta, curvature_magnitude);
      }
      return this->delta;
   }

   // compute (guarded) δ = sᵀy / sᵀs at the newest (last) entry
   double LBFGSHessian::compute_delta() const {
      assert(0 < this->number_entries_in_memory);
      const size_t newest = this->number_entries_in_memory - 1;
      const double sTy = this->D[newest];
      const auto s = this->S.column(newest);
      const double sTs = dot(s, s);
      return std::max(this->delta_lower_bound, std::min(this->delta_upper_bound, sTy/sTs));
   }
} // namespace
