// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_BQPDQUADRATICPROGRAM_H
#define UNO_BQPDQUADRATICPROGRAM_H

#include <functional>
#include <string>
#include <vector>
#include "ingredients/subproblem_solvers/QuadraticProgram.hpp"
#include "ingredients/subproblem_solvers/SolverWorkspace.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"

namespace uno {
   // forward declarations
   class Evaluations;
   class Iterate;
   class OptimizationProblem;
   class Statistics;
   class Subproblem;
   class WarmstartInformation;

   // BQPD-native QuadraticProgram. The objective gradient and the (weak-CSR) constraint Jacobian are
   // packed into a single "gradients" array held by the workspace; the variable and constraint bounds
   // are concatenated in lower_bounds/upper_bounds; the Lagrangian Hessian is exposed to BQPD's gdotx
   // callback through compute_hessian_vector_product(), which is Subproblem-free (it uses either the explicit
   // regularized Hessian stored in the workspace or an operator captured by build()).
   class BQPDQuadraticProgram : public QuadraticProgram, public SolverWorkspace {
   public:
      BQPDQuadraticProgram() = default;

      void initialize_memory(const Subproblem& subproblem) override;
      void fill(Statistics& statistics, const Subproblem& subproblem, const Iterate& current_iterate, double trust_region_radius,
         Evaluations& current_evaluations, const WarmstartInformation& warmstart_information) override;
      // data-driven build: dense objective gradient + COO constraint Jacobian + COO Lagrangian Hessian
      // (one triangle; empty for an LP). Converts COO to BQPD's weak-CSR layout internally.
      void fill(const Vector<double>& linear_objective, const Vector<uno_int>& jacobian_row_indices,
         const Vector<uno_int>& jacobian_column_indices, const Vector<double>& jacobian_values,
         const Vector<uno_int>& hessian_row_indices, const Vector<uno_int>& hessian_column_indices,
         const Vector<double>& hessian_values, const std::vector<double>& variables_lower_bounds,
         const std::vector<double>& variables_upper_bounds, const std::vector<double>& constraints_lower_bounds,
         const std::vector<double>& constraints_upper_bounds) override;

      // whether the QP has a Hessian: determines BQPD's kmax (0 for an LP). Valid after a build().
      [[nodiscard]] bool has_curvature() const { return this->use_explicit_hessian || bool(this->hessian_operator); }

      // result <- H * vector. Subproblem-free. May throw (e.g. HessianEvaluationError from the model's operator)
      void compute_hessian_vector_product(View<const double> vector, View<double> result) const;

      // result <- H * vector, called from the Fortran gdotx callback. An exception must not unwind through the Fortran
      // frames of BQPD: the failure is recorded, a zero product is returned to BQPD (here and in all the subsequent calls
      // of the same BQPD run, without calling the Hessian again), and an exception of the same kind is thrown by
      // rethrow_hessian_vector_product_exception() once BQPD has returned. A non-finite product is reported as a
      // HessianEvaluationError (BQPD may not terminate with NaNs).
      // The failure is recorded by kind, not as a std::exception_ptr: when two C++ runtimes are loaded (e.g. libc++ and
      // the libstdc++ required by a dependency), std::rethrow_exception may come from one runtime and the exception
      // object from the other, and the rethrown exception is then unusable
      void compute_hessian_vector_product_for_bqpd(View<const double> vector, View<double> result) const noexcept;
      // rethrows (and clears) the exception stored during the last BQPD run, if any
      void rethrow_hessian_vector_product_exception();
      [[nodiscard]] bool has_hessian_vector_product_exception() const {
         return this->hessian_vector_product_failure != HessianVectorProductFailure::NONE;
      }
      
      // data-driven setup: dense objective gradient + COO constraint Jacobian (row = constraint,
      // column = variable) + COO Lagrangian Hessian (one triangle; empty for an LP). Allocates native
      // storage and converts the Jacobian to BQPD's packed weak-CSR layout; stores the Hessian as COO.
      void set_from_coo(size_t number_variables, size_t number_constraints, const Vector<double>& linear_objective,
         const Vector<uno_int>& jacobian_row_indices, const Vector<uno_int>& jacobian_column_indices,
         const Vector<double>& jacobian_values, const Vector<uno_int>& hessian_row_indices,
         const Vector<uno_int>& hessian_column_indices, const Vector<double>& hessian_values);

      [[nodiscard]] double compute_hessian_quadratic_form(const Subproblem& subproblem, const Iterate& current_iterate,
         const Vector<double>& vector, Evaluations& current_evaluations) const override;

      void evaluate_functions(const OptimizationProblem& problem, const Iterate& current_iterate, Evaluations& current_evaluations,
         const WarmstartInformation& warmstart_information);

      // lower and upper bounds of variables and constraints (concatenated, length n + m)
      std::vector<double> lower_bounds{}, upper_bounds{};
      // copies of the constraint bounds before a shift (second-order corrections)
      std::vector<double> unshifted_constraints_lower_bounds{}, unshifted_constraints_upper_bounds{};
      bool constraint_bounds_shifted{false};

      [[nodiscard]] bool supports_constraint_bound_shifts() const override { return true; }
      void shift_constraint_bounds(const Vector<double>& shift) override;
      void restore_constraint_bounds() override;
      
      Vector<double> constraints{};
      Vector<double> gradients{};
      Vector<uno_int> gradients_sparsity{};
      // COO constraint Jacobian
      //Vector<uno_int> jacobian_row_indices{};
      //Vector<uno_int> jacobian_column_indices{};
      Vector<double> jacobian_values{};
      Vector<size_t> permutation_vector{};
      // COO Hessian
      Vector<uno_int> hessian_row_indices{};
      Vector<uno_int> hessian_column_indices{};
      Vector<double> hessian_values{}; // workspace
      bool hessian_evaluation_required{false};
      mutable Vector<double> hessian_vector_product{};

   private:
      // Hessian representation selected at build() time
      bool use_explicit_hessian{false};
      std::function<void(View<const double> vector, View<double> result)> hessian_operator{};
      // failure of a Hessian-vector product during a BQPD run, rethrown once BQPD has returned
      enum class HessianVectorProductFailure { NONE, EVALUATION_ERROR, USER_TERMINATION, OTHER };
      mutable HessianVectorProductFailure hessian_vector_product_failure{HessianVectorProductFailure::NONE};
      mutable std::string hessian_vector_product_failure_message{};
      
      // allocate native storage for the given problem shape
      void allocate_memory(size_t number_variables, size_t number_constraints, size_t number_jacobian_nonzeros,
         size_t number_hessian_nonzeros, bool allocate_explicit_hessian);
      // build BQPD's packed weak-CSR Jacobian sparsity (header + column indices + row-start pointers) and the
      // sorting permutation from the COO arrays already stored in jacobian_row_indices/jacobian_column_indices
      void build_gradients_sparsity_from_jacobian_coo(size_t number_variables, size_t number_constraints,
         const Vector<uno_int>& jacobian_row_indices, const Vector<uno_int>& jacobian_column_indices);
      // scatter jacobian_values into gradients[number_variables ..] using the sorting permutation
      void scatter_jacobian_values(size_t number_variables);

      void evaluate_jacobian(const OptimizationProblem& problem, const Vector<double>& primals, Evaluations& evaluations);
   };
} // namespace

#endif // UNO_BQPDQUADRATICPROGRAM_H
