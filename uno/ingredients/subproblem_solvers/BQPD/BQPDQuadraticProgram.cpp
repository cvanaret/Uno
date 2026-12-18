// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include "BQPDQuadraticProgram.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "linear_algebra/Indexing.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/UserTermination.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "symbolic/Range.hpp"
#include "tools/Exceptions.hpp"

namespace uno {
   namespace {
      // BQPD has no notion of infinite bounds: infinite bounds are clamped to ±BQPD_infinite_bound
      constexpr double BQPD_infinite_bound = 1e30;
   } // namespace

   void BQPDQuadraticProgram::initialize_memory(const Subproblem& subproblem) {
      if (subproblem.has_curvature() && !subproblem.has_hessian_operator() && !subproblem.has_hessian_matrix()) {
         throw std::runtime_error("The Hessian cannot be evaluated implicitly or explicitly");
      }
      this->number_variables = subproblem.number_variables;
      this->number_constraints = subproblem.number_constraints;
      this->number_jacobian_nonzeros = subproblem.number_jacobian_nonzeros();
      this->lower_bounds.resize(this->number_variables + this->number_constraints);
      this->upper_bounds.resize(this->number_variables + this->number_constraints);
      
      // allocate an explicit Hessian matrix if:
      // - the Hessian is not positive definite and must be regularized, or
      // - the Hessian model only has an explicit representation
      const bool allocate_explicit_hessian = (!subproblem.is_hessian_positive_definite() && subproblem.performs_primal_regularization()) ||
         !subproblem.has_hessian_operator();
      const size_t number_hessian_nonzeros = allocate_explicit_hessian ? subproblem.number_regularized_hessian_nonzeros() : 0;
      this->allocate_memory(subproblem.number_variables, subproblem.number_constraints, subproblem.number_jacobian_nonzeros(),
         number_hessian_nonzeros, allocate_explicit_hessian);

      // save sparsity patterns of objective gradient and constraint Jacobian into the BQPD workspace
      this->build_gradients_sparsity_from_jacobian_coo(subproblem.number_variables, subproblem.number_constraints,
         subproblem.get_jacobian_row_indices(), subproblem.get_jacobian_column_indices());

      if (allocate_explicit_hessian) {
         subproblem.compute_regularized_hessian_sparsity(this->hessian_row_indices.view(),
            this->hessian_column_indices.view(), Indexing::C_indexing);
      }
      if (subproblem.has_hessian_operator()) {
         this->hessian_vector_product.resize(subproblem.number_variables);
      }
   }
   
   void BQPDQuadraticProgram::allocate_memory(size_t number_variables, size_t number_constraints, size_t number_jacobian_nonzeros,
         size_t number_hessian_nonzeros, bool allocate_explicit_hessian) {
      this->constraints.resize(number_constraints);

      // Jacobian + objective gradient: gradients is a concatenation of the dense objective gradient and the
      // sparse (weak-CSR) constraint Jacobian; gradients_sparsity is BQPD's "la" array
      this->gradients.resize(number_variables + number_jacobian_nonzeros);
      this->gradients_sparsity.resize(1 + number_variables + number_jacobian_nonzeros + 1 + number_constraints + 1);
      this->jacobian_values.resize(number_jacobian_nonzeros);

      if (allocate_explicit_hessian) {
         this->hessian_row_indices.resize(number_hessian_nonzeros);
         this->hessian_column_indices.resize(number_hessian_nonzeros);
         this->hessian_values.resize(number_hessian_nonzeros);
      }
   }

   void BQPDQuadraticProgram::fill(Statistics& statistics, const Subproblem& subproblem, const Iterate& current_iterate,
         double trust_region_radius, Evaluations& current_evaluations, const WarmstartInformation& warmstart_information) {
      // evaluate objective gradient + constraint Jacobian (packed into workspace.gradients)
      this->evaluate_functions(subproblem.problem, current_iterate, current_evaluations,
         warmstart_information);

      // variable bounds
      if (warmstart_information.trust_region_changed) {
         subproblem.set_variables_bounds(current_iterate, this->lower_bounds, this->upper_bounds, trust_region_radius);
      }
      // constraint bounds
      if (warmstart_information.constraint_bounds_changed || warmstart_information.new_iterate) {
         auto constraints_lower_bounds = view(this->lower_bounds, this->number_variables,
            this->number_variables + this->number_constraints);
         auto constraints_upper_bounds = view(this->upper_bounds, this->number_variables,
            this->number_variables + this->number_constraints);
         subproblem.set_constraints_bounds(constraints_lower_bounds, constraints_upper_bounds, this->constraints);
      }
      // replace INFs with large finite values (TODO: is that really useful?)
      for (size_t index: Range(this->number_variables + this->number_constraints)) {
         this->lower_bounds[index] = std::max(-BQPD_infinite_bound, this->lower_bounds[index]);
         this->upper_bounds[index] = std::min(BQPD_infinite_bound, this->upper_bounds[index]);
      }

      // choose the Hessian representation for the gdotx callback. This mirrors the logic formerly in
      // the callback: use the explicit matrix if the Hessian must be regularized or no operator exists.
      this->use_explicit_hessian = (!subproblem.is_hessian_positive_definite() && subproblem.performs_primal_regularization()) ||
         !subproblem.has_hessian_operator();
      if (this->use_explicit_hessian) {
         if (!subproblem.has_hessian_matrix()) {
            throw std::runtime_error("The Lagrangian Hessian has no appropriate representation");
         }
         // evaluate + regularize the explicit Hessian once per iterate
         if (this->hessian_evaluation_required) {
            subproblem.evaluate_lagrangian_hessian(statistics, current_iterate, this->hessian_values.view(), current_evaluations);
            subproblem.regularize_lagrangian_hessian(statistics, this->hessian_values.view());
            this->hessian_evaluation_required = false;
         }
         this->hessian_operator = nullptr;
      }
      else {
         // matrix-free Hessian-vector product evaluated at the current iterate
         this->hessian_operator = [&current_iterate, &current_evaluations, &subproblem](View<const double> vector, View<double> result) {
            subproblem.compute_hessian_vector_product(current_iterate, current_iterate.primals.view(), vector, result, current_evaluations);
         };
      }
   }

   void BQPDQuadraticProgram::fill(const Vector<double>& linear_objective,
         const Vector<uno_int>& jacobian_row_indices, const Vector<uno_int>& jacobian_column_indices,
         const Vector<double>& jacobian_values,
         const Vector<uno_int>& hessian_row_indices, const Vector<uno_int>& hessian_column_indices,
         const Vector<double>& hessian_values,
         const std::vector<double>& variables_lower_bounds, const std::vector<double>& variables_upper_bounds,
         const std::vector<double>& constraints_lower_bounds, const std::vector<double>& constraints_upper_bounds) {
      // reject malformed data before anything is (re)allocated or written
      QuadraticProgram::validate_coo_data(linear_objective, jacobian_row_indices, jacobian_column_indices, jacobian_values,
         hessian_row_indices, hessian_column_indices, hessian_values, variables_lower_bounds, variables_upper_bounds,
         constraints_lower_bounds, constraints_upper_bounds);

      // infer the dimensions from the data
      this->number_variables = linear_objective.size();
      this->number_constraints = constraints_lower_bounds.size();

      // allocate native storage and convert the COO Jacobian to BQPD's packed weak-CSR layout; the COO
      // Hessian is stored as-is and consumed by the symmetric matvec in compute_hessian_vector_product()
      this->set_from_coo(this->number_variables, this->number_constraints, linear_objective,
         jacobian_row_indices, jacobian_column_indices, jacobian_values,
         hessian_row_indices, hessian_column_indices, hessian_values);

      // concatenated variable + constraint bounds, with INFs clamped to large finite values
      this->lower_bounds.resize(this->number_variables + this->number_constraints);
      this->upper_bounds.resize(this->number_variables + this->number_constraints);
      for (size_t variable_index: Range(this->number_variables)) {
         this->lower_bounds[variable_index] = std::max(-BQPD_infinite_bound, variables_lower_bounds[variable_index]);
         this->upper_bounds[variable_index] = std::min(BQPD_infinite_bound, variables_upper_bounds[variable_index]);
      }
      for (size_t constraint_index: Range(this->number_constraints)) {
         this->lower_bounds[this->number_variables + constraint_index] = std::max(-BQPD_infinite_bound, constraints_lower_bounds[constraint_index]);
         this->upper_bounds[this->number_variables + constraint_index] = std::min(BQPD_infinite_bound, constraints_upper_bounds[constraint_index]);
      }

      // explicit Hessian (no operator) in the data-driven path; an empty Hessian means an LP
      this->use_explicit_hessian = (0 < hessian_values.size());
      this->hessian_operator = nullptr;
   }

   void BQPDQuadraticProgram::compute_hessian_vector_product(View<const double> vector, View<double> result) const {
      result.fill(0.);
      if (this->use_explicit_hessian) {
         // explicit symmetric COO matvec (only the lower/upper triangle is stored)
         const size_t number_hessian_nonzeros = this->hessian_values.size();
         for (size_t nonzero_index: Range(number_hessian_nonzeros)) {
            const size_t row_index = static_cast<size_t>(this->hessian_row_indices[nonzero_index]);
            const size_t column_index = static_cast<size_t>(this->hessian_column_indices[nonzero_index]);
            const double entry = this->hessian_values[nonzero_index];
            result[row_index] += entry * vector[column_index];
            if (row_index != column_index) {
               result[column_index] += entry * vector[row_index];
            }
         }
      }
      else if (this->hessian_operator) {
         this->hessian_operator(vector, result);
      }
      else {
         throw std::runtime_error("The Lagrangian Hessian has no appropriate representation");
      }
   }
   
   void BQPDQuadraticProgram::compute_hessian_vector_product_for_bqpd(View<const double> vector, View<double> result) const noexcept {
      // a previous product of this BQPD run failed: do not evaluate the Hessian again
      if (this->has_hessian_vector_product_exception()) {
         result.fill(0.);
         return;
      }
      try {
         this->compute_hessian_vector_product(vector, result);
         for (size_t variable_index: Range(result.size())) {
            if (!std::isfinite(result[variable_index])) {
               this->hessian_vector_product_failure = HessianVectorProductFailure::EVALUATION_ERROR;
               break;
            }
         }
      }
      catch (const EvaluationError&) {
         this->hessian_vector_product_failure = HessianVectorProductFailure::EVALUATION_ERROR;
      }
      catch (const UserTermination&) {
         this->hessian_vector_product_failure = HessianVectorProductFailure::USER_TERMINATION;
      }
      catch (const std::exception& exception) {
         this->hessian_vector_product_failure = HessianVectorProductFailure::OTHER;
         this->hessian_vector_product_failure_message = exception.what();
      }
      catch (...) {
         this->hessian_vector_product_failure = HessianVectorProductFailure::OTHER;
         this->hessian_vector_product_failure_message = "An unknown exception was thrown by the Hessian-vector product";
      }
      if (this->has_hessian_vector_product_exception()) {
         result.fill(0.);
      }
   }

   void BQPDQuadraticProgram::rethrow_hessian_vector_product_exception() {
      const HessianVectorProductFailure failure = this->hessian_vector_product_failure;
      this->hessian_vector_product_failure = HessianVectorProductFailure::NONE;
      switch (failure) {
         case HessianVectorProductFailure::NONE:
            return;
         case HessianVectorProductFailure::EVALUATION_ERROR:
            throw HessianEvaluationError();
         case HessianVectorProductFailure::USER_TERMINATION:
            throw UserTermination();
         case HessianVectorProductFailure::OTHER:
            throw std::runtime_error(this->hessian_vector_product_failure_message);
      }
   }

   void BQPDQuadraticProgram::set_from_coo(size_t number_variables, size_t number_constraints, const Vector<double>& linear_objective,
         const Vector<uno_int>& jacobian_row_indices, const Vector<uno_int>& jacobian_column_indices,
         const Vector<double>& jacobian_values,
         const Vector<uno_int>& hessian_row_indices, const Vector<uno_int>& hessian_column_indices,
         const Vector<double>& hessian_values) {
      const size_t number_jacobian_nonzeros = jacobian_values.size();
      const size_t number_hessian_nonzeros = hessian_values.size();
      const bool has_explicit_hessian = (0 < number_hessian_nonzeros);
      this->allocate_memory(number_variables, number_constraints, number_jacobian_nonzeros, number_hessian_nonzeros,
         has_explicit_hessian);

      // dense objective gradient -> gradients[0 .. number_variables)
      for (size_t variable_index: Range(number_variables)) {
         this->gradients[variable_index] = linear_objective[variable_index];
      }

      // constraint Jacobian: copy the values, build the weak-CSR sparsity, scatter the values
      for (size_t nonzero_index: Range(number_jacobian_nonzeros)) {
         this->jacobian_values[nonzero_index] = jacobian_values[nonzero_index];
      }
      this->build_gradients_sparsity_from_jacobian_coo(number_variables, number_constraints, jacobian_row_indices,
         jacobian_column_indices);
      this->scatter_jacobian_values(number_variables);

      // Lagrangian Hessian: stored as COO, consumed directly by the symmetric matvec in
      // BQPDQuadraticProgram::compute_hessian_vector_product()
      for (size_t nonzero_index: Range(number_hessian_nonzeros)) {
         this->hessian_row_indices[nonzero_index] = hessian_row_indices[nonzero_index];
         this->hessian_column_indices[nonzero_index] = hessian_column_indices[nonzero_index];
         this->hessian_values[nonzero_index] = hessian_values[nonzero_index];
      }
      this->hessian_evaluation_required = false;
   }

   double BQPDQuadraticProgram::compute_hessian_quadratic_form(const Subproblem& subproblem, const Iterate& current_iterate,
         const Vector<double>& vector, Evaluations& current_evaluations) const {
      // use the same Hessian representation as the QP that was solved (selected in fill())
      if (this->use_explicit_hessian) { // explicit (possibly regularized) matrix
         double quadratic_product = 0.;
         const size_t number_hessian_nonzeros = this->hessian_values.size();
         for (size_t nonzero_index: Range(number_hessian_nonzeros)) {
            const size_t row_index = static_cast<size_t>(this->hessian_row_indices[nonzero_index]);
            const size_t column_index = static_cast<size_t>(this->hessian_column_indices[nonzero_index]);
            const double entry = this->hessian_values[nonzero_index];
            if (row_index >= vector.size() || column_index >= vector.size()) {
               throw std::runtime_error("Dimension mismatch in BQPDQuadraticProgram::compute_hessian_quadratic_form");
            }

            const double factor = (row_index != column_index) ? 2. : 1.;
            quadratic_product += factor * entry * vector[row_index] * vector[column_index];
         }
         return quadratic_product;
      }
      else if (subproblem.has_hessian_operator()) { // linear operator
         // TODO compute the quadratic form directly without temporary result
         // compute Hv
         subproblem.compute_hessian_vector_product(current_iterate, current_iterate.primals.view(), vector.view(),
            this->hessian_vector_product.view(), current_evaluations);
         // compute the dot product <v, Hv>
         return dot(view(vector, 0, subproblem.number_variables), this->hessian_vector_product);
      }
      else {
         throw std::runtime_error("The Lagrangian Hessian has no appropriate representation");
      }
   }

   void BQPDQuadraticProgram::evaluate_functions(const OptimizationProblem& problem, const Iterate& current_iterate,
         Evaluations& current_evaluations, const WarmstartInformation& warmstart_information) {
      // evaluate the functions based on warmstart information
      // gradients is a concatenation of the dense objective gradient and the sparse Jacobian
      if (warmstart_information.new_iterate) {
         this->gradients.fill(0.);
         problem.evaluate_objective_gradient(current_iterate, this->gradients.view(), current_evaluations);
         problem.evaluate_constraints(current_iterate, this->constraints.view(), current_evaluations);
         this->evaluate_jacobian(problem, current_iterate.primals, current_evaluations);
         this->hessian_evaluation_required = true;
      }
   }

   // build BQPD's "la" sparsity array (gradients_sparsity) and the sorting permutation from the COO Jacobian
   // already present in jacobian_row_indices/jacobian_column_indices. Shared by the Subproblem path and the
   // data-driven path so that both produce exactly the same native layout.
   void BQPDQuadraticProgram::build_gradients_sparsity_from_jacobian_coo(size_t number_variables, size_t number_constraints,
         const Vector<uno_int>& jacobian_row_indices, const Vector<uno_int>& jacobian_column_indices) {
      const size_t number_jacobian_nonzeros = jacobian_row_indices.size();

      // header
      const size_t position_of_row_starts = 1 + number_variables + number_jacobian_nonzeros;
      this->gradients_sparsity[0] = static_cast<int>(position_of_row_starts);

      // dense objective gradient
      for (size_t variable_index: Range(number_variables)) {
         this->gradients_sparsity[1 + variable_index] = static_cast<int>(variable_index + Indexing::Fortran_indexing);
      }

      this->gradients_sparsity[position_of_row_starts] = 1; // always starts at 1
      this->gradients_sparsity[position_of_row_starts + 1] = static_cast<int>(1 + number_variables); // dense objective gradient

      // BQPD (sparse) requires a (weak) CSR Jacobian: the entries should be in increasing constraint indices.
      // Since the COO format does not require this, we need to convert from COO to CSR by permutating the entries. To
      // this end, we compute a permutation vector once and for all that contains the correct ordering of terms.
      // The permutation vector is initially filled with [0, 1, ..., number_jacobian_nonzeros-1]
      this->permutation_vector.resize(number_jacobian_nonzeros);
      std::iota(this->permutation_vector.begin(), this->permutation_vector.end(), 0);
      // sort the permutation vector such that the row indices (constraints) of the Jacobian sparsity are in increasing order
      // see https://stackoverflow.com/questions/17554242/how-to-obtain-the-index-permutation-after-the-sorting
      std::sort(this->permutation_vector.begin(), this->permutation_vector.end(),
          [&](const size_t& i, const size_t& j) {
             return (jacobian_row_indices[i] < jacobian_row_indices[j]);
          }
      );

      // copy the COO format into BQPD's CSR format
      int current_constraint = 0;
      for (size_t jacobian_nonzero_index: Range(number_jacobian_nonzeros)) {
         const size_t permuted_nonzero_index = this->permutation_vector[jacobian_nonzero_index];
         const uno_int variable_index = jacobian_column_indices[permuted_nonzero_index];
         const uno_int constraint_index = jacobian_row_indices[permuted_nonzero_index];
         // validate before anything is written (both paths into this function can carry user-provided COO data)
         if (variable_index < 0 || static_cast<size_t>(variable_index) >= number_variables) {
            throw OutOfRange("BQPDQuadraticProgram: Jacobian column index " + std::to_string(variable_index) +
               " is out of range [0, " + std::to_string(number_variables) + ")");
         }
         if (constraint_index < 0 || static_cast<size_t>(constraint_index) >= number_constraints) {
            throw OutOfRange("BQPDQuadraticProgram: Jacobian row index " + std::to_string(constraint_index) +
               " is out of range [0, " + std::to_string(number_constraints) + ")");
         }

         // variable index
         this->gradients_sparsity[1 + number_variables + jacobian_nonzero_index] = variable_index +
            Indexing::Fortran_indexing;
         // constraint index: fill the starts of the rows up to this one (empty rows get the same start)
         while (current_constraint < constraint_index) {
            ++current_constraint;
            this->gradients_sparsity[1 + number_variables + number_jacobian_nonzeros + 1 +
               static_cast<size_t>(current_constraint)] = static_cast<int>(number_variables +
                  jacobian_nonzero_index) + Indexing::Fortran_indexing;
         }
      }
      // fill the remaining (trailing) empty rows
      while (current_constraint < static_cast<int>(number_constraints)) {
         ++current_constraint;
         this->gradients_sparsity[1 + number_variables + number_jacobian_nonzeros + 1 +
            static_cast<size_t>(current_constraint)] = static_cast<int>(number_variables + number_jacobian_nonzeros) +
            Indexing::Fortran_indexing;
      }
   }

   void BQPDQuadraticProgram::scatter_jacobian_values(size_t number_variables) {
      // copy the Jacobian values with permutation into &this->gradients[number_variables]
      const size_t number_jacobian_nonzeros = this->jacobian_values.size();
      for (size_t nonzero_index: Range(number_jacobian_nonzeros)) {
         const size_t permuted_nonzero_index = this->permutation_vector[nonzero_index];
         this->gradients[number_variables + nonzero_index] = this->jacobian_values[permuted_nonzero_index];
      }
   }

   void BQPDQuadraticProgram::evaluate_jacobian(const OptimizationProblem& problem, const Vector<double>& primals,
         Evaluations& evaluations) {
      problem.evaluate_jacobian(primals, this->jacobian_values.view(), evaluations);
      this->scatter_jacobian_values(problem.number_variables);
   }
   void BQPDQuadraticProgram::shift_constraint_bounds(const Vector<double>& shift) {
      this->restore_constraint_bounds();
      this->unshifted_constraints_lower_bounds.assign(this->lower_bounds.begin() + static_cast<std::ptrdiff_t>(this->number_variables),
         this->lower_bounds.end());
      this->unshifted_constraints_upper_bounds.assign(this->upper_bounds.begin() + static_cast<std::ptrdiff_t>(this->number_variables),
         this->upper_bounds.end());
      for (size_t constraint_index: Range(this->number_constraints)) {
         double& lower_bound = this->lower_bounds[this->number_variables + constraint_index];
         double& upper_bound = this->upper_bounds[this->number_variables + constraint_index];
         if (-BQPD_infinite_bound < lower_bound) {
            lower_bound -= shift[constraint_index];
         }
         if (upper_bound < BQPD_infinite_bound) {
            upper_bound -= shift[constraint_index];
         }
      }
      this->constraint_bounds_shifted = true;
   }

   void BQPDQuadraticProgram::restore_constraint_bounds() {
      if (this->constraint_bounds_shifted) {
         std::copy(this->unshifted_constraints_lower_bounds.begin(), this->unshifted_constraints_lower_bounds.end(),
            this->lower_bounds.begin() + static_cast<std::ptrdiff_t>(this->number_variables));
         std::copy(this->unshifted_constraints_upper_bounds.begin(), this->unshifted_constraints_upper_bounds.end(),
            this->upper_bounds.begin() + static_cast<std::ptrdiff_t>(this->number_variables));
         this->constraint_bounds_shifted = false;
      }
   }
} // namespace