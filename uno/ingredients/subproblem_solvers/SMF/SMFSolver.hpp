// Copyright (c) 2026 Daniel Lilintal
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_SMFSOLVER_H
#define UNO_SMFSOLVER_H

#include <vector>
#include <smf/smf_c.h>
#include "../DirectSymmetricIndefiniteLinearSolver.hpp"
#include "../COOLinearSystem.hpp"
#include "../PivotingToleranceSchedule.hpp"
#include "linear_algebra/Indexing.hpp"

namespace uno {
   struct SMFSettings {
      // smf's default pivoting tolerance is 1e-8
      static constexpr double max_pivtol = 1e-4;
      static constexpr double pivtol_increase_exponent = 0.75;
   };

   // Interface to smf (https://github.com/danlil240/smf-solver), a multifrontal solver for sparse symmetric indefinite
   // systems, through its C API. smf expects one triangle of the matrix in CSC format, whereas Uno assembles the matrix
   // in COO format: the COO -> CSC mapping (with summation of the duplicate entries) is computed once during the symbolic
   // analysis and reused by the factorizations.
   class SMFSolver: public DirectSymmetricIndefiniteLinearSolver<double> {
   public:
      SMFSolver();
      ~SMFSolver() override;
      SMFSolver(const SMFSolver&) = delete;
      SMFSolver& operator=(const SMFSolver&) = delete;

      void initialize_memory() override;

      void do_symbolic_analysis() override;

      [[nodiscard]] Inertia get_inertia() const override;
      [[nodiscard]] size_t number_negative_eigenvalues() const override;
      [[nodiscard]] bool matrix_is_singular() const override;
      [[nodiscard]] size_t rank() const override;
      [[nodiscard]] bool increase_pivoting_tolerance() override;
      [[nodiscard]] std::optional<size_t> number_delayed_pivots() const override;
      [[nodiscard]] std::optional<size_t> number_factor_entries() const override;

      [[nodiscard]] LinearSystem& get_linear_system() override;
      [[nodiscard]] COOLinearSystem& get_coo_linear_system() override;

   protected:
      void factorize(bool is_matrix_positive_definite) override;
      void solve(const double* rhs, double* solution, size_t number_of_rhs) override;

      smf_ipm_session_t session{nullptr};
      smf_ipm_control_t control{};
      smf_ipm_info_t info{}; // diagnostics of the last factorization
      COOLinearSystem linear_system{Indexing::Fortran_indexing};
      PivotingToleranceSchedule pivoting_tolerance_schedule{SMFSettings::max_pivtol, SMFSettings::pivtol_increase_exponent};

      // lower triangle in CSC format (0-based, unsorted rows within a column)
      std::vector<int> column_pointers{};
      std::vector<int> row_indices{};
      std::vector<double> values{};
      // position of each COO entry in the CSC arrays
      std::vector<size_t> coo_to_csc{};

      bool analysis_performed{false};
      bool factorization_performed{false};
      // smf perturbed pivots and cannot certify the inertia: no solve is possible
      bool inexact_inertia{false};

      void compute_csc_pattern();
   };
} // namespace

#endif // UNO_SMFSOLVER_H
