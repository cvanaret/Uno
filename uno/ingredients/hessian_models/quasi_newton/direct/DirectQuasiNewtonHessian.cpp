// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cassert>
#include "DirectQuasiNewtonHessian.hpp"
#include "model/Model.hpp"
#include "options/Options.hpp"

namespace uno {
   DirectQuasiNewtonHessian::DirectQuasiNewtonHessian(const std::string_view name, const Model& model, double objective_multiplier,
      const Options& options):
         QuasiNewtonHessian(name, model, objective_multiplier, options) {
   }

   bool DirectQuasiNewtonHessian::has_hessian_operator() const {
      return true;
   }

   // this will NOT be called by WoodburyEQPSolver
   bool DirectQuasiNewtonHessian::has_hessian_matrix() const {
      // never form the explicit, dense matrix
      return false;
   }

   bool DirectQuasiNewtonHessian::has_curvature() const {
      return true;
   }

   // this can only be called by WoodburyEQPSolver
   size_t DirectQuasiNewtonHessian::number_nonzeros() const {
      // count only the diagonal contribution
      return this->model.number_variables;
   }

   // this can only be called by WoodburyEQPSolver
   void DirectQuasiNewtonHessian::compute_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const {
      // diagonal contribution
      for (size_t variable_index: Range(this->model.number_variables)) {
         row_indices[variable_index] = static_cast<uno_int>(variable_index) + solver_indexing;
         column_indices[variable_index] = static_cast<uno_int>(variable_index) + solver_indexing;
      }
   }

   // forms the diagonal part of the L-BFGS Hessian approximation
   // this can only be called by WoodburyEQPSolver
   void DirectQuasiNewtonHessian::evaluate_hessian(Statistics& /*statistics*/, const Vector<double>& /*primal_variables*/,
         double /*objective_multiplier*/, const Vector<double>& /*constraint_multipliers*/, View<double> hessian_values,
         Evaluations& /*evaluations*/) {
      // recompute the Hessian representation if the limited memory was updated
      if (this->hessian_recomputation_required) {
         this->recompute_hessian_representation();
         this->hessian_recomputation_required = false;
      }

      // diagonal contribution
      DEBUG << "Setting diagonal contribution of L-BFGS Hessian\n";
      for (size_t variable_index: Range(this->model.number_variables)) {
         hessian_values[variable_index] = this->delta;
      }
   }
   void DirectQuasiNewtonHessian::add_correction_matrix_vector_product(View<const double> vector, View<double> result,
         View<double> coefficients) const {
      const size_t rank = this->get_correction_rank();
      assert(rank <= coefficients.size());
      assert(this->model.number_variables <= vector.size() && this->model.number_variables <= result.size());
      // Consume the input before updating the output, including when the views overlap.
      for (size_t column_index: Range(rank)) {
         const auto column = this->get_correction_column(column_index);
         coefficients[column_index] = this->get_correction_column_scaling(column_index) *
            dot(column, view(vector.data(), column.size()));
      }
      for (size_t column_index: Range(rank)) {
         const auto column = this->get_correction_column(column_index);
         blas1::add(column.size(), coefficients[column_index], column.data(), result.data());
      }
   }
} // namespace
