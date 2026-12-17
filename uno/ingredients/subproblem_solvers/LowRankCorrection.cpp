// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include "LowRankCorrection.hpp"
#include "DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/DirectQuasiNewtonHessian.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "linear_algebra/CompensatedSum.hpp"
#include "model/Model.hpp"
#include "symbolic/Multiplication.hpp"
#include "symbolic/Transpose.hpp"
#include "tools/Logger.hpp"

namespace uno {
   void NoLowRankCorrection::solve(DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, const Vector<double>& rhs,
         Vector<double>& solution) {
      linear_solver.solve_indefinite_system(rhs.data(), solution.data(), 1);
   }

   namespace {
      // (re)allocate a matrix only when its dimensions change
      void resize(std::optional<DenseMatrix<double>>& matrix, size_t number_rows, size_t number_columns) {
         if (!matrix.has_value() || matrix->number_rows != number_rows || matrix->number_columns != number_columns) {
            matrix.emplace(number_rows, number_columns);
         }
      }

      Inertia bunch_kaufman_inertia(const DenseMatrix<double>& factors, const std::vector<int>& ipiv) {
         size_t positive = 0, negative = 0, zero = 0;
         for (size_t k = 0; k < ipiv.size();) {
            const double diagonal = factors.entry(k, k);
            if (!std::isfinite(diagonal)) {
               throw std::runtime_error("WoodburyCorrection: non-finite pivot");
            }
            if (0 < ipiv[k]) {
               positive += (0. < diagonal);
               negative += (diagonal < 0.);
               zero += (diagonal == 0.);
               ++k;
            }
            else {
               if (ipiv[k] == 0 || k + 1 == ipiv.size() || ipiv[k + 1] != ipiv[k]) {
                  throw std::runtime_error("WoodburyCorrection: invalid Bunch-Kaufman pivots");
               }
               const double off_diagonal = factors.entry(k + 1, k);
               if (!std::isfinite(off_diagonal) || !std::isfinite(factors.entry(k + 1, k + 1))) {
                  throw std::runtime_error("WoodburyCorrection: non-finite pivot");
               }
               if (off_diagonal == 0.) {
                  throw std::runtime_error("WoodburyCorrection: invalid Bunch-Kaufman pivot block");
               }
               // DSYTRF's Bunch-Kaufman pivot test guarantees a negative determinant for every 2-by-2 block.
               ++positive;
               ++negative;
               k += 2;
            }
         }
         return {positive, negative, zero};
      }
   } // namespace

   WoodburyCorrection::WoodburyCorrection(const DirectQuasiNewtonHessian& hessian_model): hessian_model(hessian_model) {
      assert(!this->hessian_model.has_hessian_matrix());
   }

   // precondition: the augmented matrix A has been factorized and is nonsingular
   void WoodburyCorrection::update(const Subproblem& subproblem, DirectSymmetricIndefiniteLinearSolver<double>& linear_solver) {
      this->is_up_to_date = false;
      this->correction_rank = this->hessian_model.get_correction_rank();
      this->correction_inertia.reset();
      this->scaling_positive = this->scaling_negative = 0;
      DEBUG << "Correction rank: " << this->correction_rank << '\n';
      if (this->correction_rank == 0) {
         return;
      }
      const size_t dimension = linear_solver.get_linear_system().dimension;
      resize(this->W, dimension, this->correction_rank);
      resize(this->Z, dimension, this->correction_rank);
      resize(this->T, this->correction_rank, this->correction_rank);
      this->c.resize(this->correction_rank);
      this->d.resize(this->correction_rank);

      // W = E: the correction columns live in the primal rows, the other rows are 0
      const size_t number_variables = subproblem.problem.model.number_variables;
      for (size_t column_index: Range(this->correction_rank)) {
         auto W_column = this->W->column(column_index);
         view(W_column, 0, number_variables) = this->hessian_model.get_correction_column(column_index);
         view(W_column, number_variables, dimension).fill(0.);
      }
      // W = R E, then Z = M W (all correction columns as right-hand sides at once)
      linear_solver.solve_lower_factor(this->W->data(), this->correction_rank);
      std::copy(this->W->data(), this->W->data() + dimension * this->correction_rank, this->Z->data());
      linear_solver.solve_middle_factor(this->Z->data(), this->correction_rank);

      // T = C⁻¹ + Wᵀ Z, then factorize it in place
      this->T->fill(0.);
      for (size_t column_index: Range(this->correction_rank)) {
         const double coefficient = this->hessian_model.get_correction_column_scaling(column_index);
         const double inverse = 1. / coefficient;
         if (!std::isfinite(coefficient) || !std::isfinite(inverse)) {
            throw std::runtime_error("WoodburyCorrection: invalid rank-one coefficient");
         }
         if (0. < coefficient) ++this->scaling_positive;
         else ++this->scaling_negative;
         this->T->entry(column_index, column_index) = inverse;
      }
      *this->T += transpose(*this->W) * *this->Z;
      for (size_t column: Range(this->correction_rank)) {
         for (size_t row: Range(column, this->correction_rank)) {
            if (!std::isfinite(this->T->entry(row, column))) {
               throw std::runtime_error("WoodburyCorrection: non-finite correction matrix");
            }
         }
      }
      DEBUG2 << "T = " << *this->T;
      auto [success, ipiv] = this->T->compute_bunch_kaufman_factorization();
      this->correction_inertia.emplace(bunch_kaufman_inertia(*this->T, ipiv));
      if (!success && this->correction_inertia->zero == 0) {
         throw std::runtime_error("WoodburyCorrection: the Bunch-Kaufman factorization failed");
      }
      this->ipiv = std::move(ipiv);
      this->is_up_to_date = true;
   }

   Inertia WoodburyCorrection::get_inertia(const Inertia& base_inertia) const {
      if (this->correction_rank == 0) return base_inertia;
      assert(base_inertia.zero == 0 && this->correction_inertia);
      // Haynsworth: inertia(A + E C Eᵀ) = inertia(A) + inertia(-T) - inertia(-C⁻¹).
      const size_t positive = base_inertia.positive + this->correction_inertia->negative;
      const size_t negative = base_inertia.negative + this->correction_inertia->positive;
      if (positive < this->scaling_negative || negative < this->scaling_positive) {
         throw std::runtime_error("WoodburyCorrection: inconsistent inertia");
      }
      return {positive - this->scaling_negative, negative - this->scaling_positive, this->correction_inertia->zero};
   }

   void WoodburyCorrection::add_matrix_vector_product(View<const double> vector, View<double> result,
         View<double> compensation) {
      if (this->correction_rank == 0) return;
      if (compensation.empty()) {
         this->hessian_model.add_correction_matrix_vector_product(vector, result, this->c.view());
         return;
      }
      assert(result.size() <= compensation.size());
      for (size_t column_index: Range(this->correction_rank)) {
         const auto column = this->hessian_model.get_correction_column(column_index);
         double sum = 0., correction = 0.;
         for (size_t index: Range(column.size())) {
            compensated_add_product(sum, correction, column[index], vector[index]);
         }
         const double scaling = this->hessian_model.get_correction_column_scaling(column_index);
         this->c[column_index] = scaling * sum;
         this->d[column_index] = scaling * correction;
         if (std::isfinite(this->c[column_index])) {
            this->d[column_index] += std::fma(scaling, sum, -this->c[column_index]);
         }
      }
      for (size_t column_index: Range(this->correction_rank)) {
         const auto column = this->hessian_model.get_correction_column(column_index);
         for (size_t index: Range(column.size())) {
            compensated_add_product(result[index], compensation[index], this->c[column_index], column[index]);
            compensated_add_product(result[index], compensation[index], this->d[column_index], column[index]);
         }
      }
   }

   // solution = Rᵀ M (u - W T⁻¹ Zᵀ u) with u = R rhs
   void WoodburyCorrection::solve(DirectSymmetricIndefiniteLinearSolver<double>& linear_solver, const Vector<double>& rhs,
         Vector<double>& solution) {
      if (!this->is_up_to_date) {
         // update() was not called after the last factorization of A (singular or overwritten): W, Z and T are those
         // of a previous factorization. Without correction, the full matrix is A (plain solve)
         if (0 < this->hessian_model.get_correction_rank()) {
            throw std::runtime_error("WoodburyCorrection: the correction is not up to date with the factorization");
         }
         this->correction_rank = 0;
      }
      if (this->correction_rank == 0) {
         linear_solver.solve_indefinite_system(rhs.data(), solution.data(), 1);
         return;
      }
      if (!this->correction_inertia || 0 < this->correction_inertia->zero) {
         throw std::runtime_error("WoodburyCorrection: the full matrix is singular");
      }
      solution = rhs;
      linear_solver.solve_lower_factor(solution.data(), 1);
      this->c = transpose(*this->Z) * solution;
      if (!solve_bunch_kaufman(*this->T, this->c, this->d, this->ipiv)) {
         throw std::runtime_error("WoodburyCorrection: the Bunch-Kaufman solve failed");
      }
      solution -= *this->W * this->d;
      linear_solver.solve_middle_factor(solution.data(), 1);
      linear_solver.solve_upper_factor(solution.data(), 1);
   }
} // namespace
