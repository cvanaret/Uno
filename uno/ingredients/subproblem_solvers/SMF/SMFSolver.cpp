// Copyright (c) 2026 Daniel Lilintal
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cassert>
#include <limits>
#include <stdexcept>
#include "SMFSolver.hpp"
#include "linear_algebra/Vector.hpp"
#include "tools/Logger.hpp"

namespace uno {
   SMFSolver::SMFSolver(): DirectSymmetricIndefiniteLinearSolver<double>() {
      INFO << "Running smf v" << smf_version() << '\n';
      if (smf_c_abi_version() != SMF_C_ABI_VERSION) {
         throw std::runtime_error("The smf library and its header have different ABI versions");
      }
      smf_ipm_default_control(&this->control);
      if (smf_ipm_create(&this->session) != SMF_OK) {
         throw std::runtime_error("smf could not be initialized");
      }
   }

   SMFSolver::~SMFSolver() {
      smf_ipm_free(&this->session);
   }

   void SMFSolver::initialize_memory() {
      this->column_pointers.resize(this->linear_system.dimension + 1);
      this->row_indices.reserve(this->linear_system.number_nonzeros);
      this->coo_to_csc.resize(this->linear_system.number_nonzeros);
   }

   void SMFSolver::do_symbolic_analysis() {
      assert(!this->analysis_performed);

      this->compute_csc_pattern();
      // without values, smf postpones the analysis to the first factorization: its ordering can then depend on the values
      const int status = smf_ipm_analyse(this->session, static_cast<int>(this->linear_system.dimension),
         this->column_pointers.data(), this->row_indices.data(), nullptr, &this->control, nullptr);
      if (status != SMF_OK) {
         throw std::runtime_error("smf could not compute the symbolic analysis");
      }
      this->analysis_performed = true;
   }

   void SMFSolver::factorize(bool /*is_matrix_positive_definite*/) {
      assert(this->analysis_performed);

      // assemble the CSC values, summing the duplicate entries
      std::fill(this->values.begin(), this->values.end(), 0.);
      for (size_t index = 0; index < this->linear_system.number_nonzeros; ++index) {
         this->values[this->coo_to_csc[index]] += this->linear_system.matrix_values[index];
      }

      const int status = smf_ipm_factor(this->session, SMF_INDEF, this->values.data(), &this->control, &this->info, nullptr);
      this->inexact_inertia = (status == SMF_ERR_INEXACT_INERTIA);
      if (this->inexact_inertia) {
         // reported as a singular matrix via matrix_is_singular() and the inertia
         DEBUG << "smf perturbed pivots: the inertia is not exact\n";
      }
      // a singular matrix is not a failure: it is reported via matrix_is_singular() and the inertia
      else if (status != SMF_OK && status != SMF_ERR_SINGULAR) {
         throw std::runtime_error("smf could not compute the factorization");
      }
      this->factorization_performed = true;
   }

   void SMFSolver::solve(const double* rhs, double* solution, size_t number_of_rhs) {
      assert(this->factorization_performed);

      const size_t dimension = this->linear_system.dimension;
      if (this->inexact_inertia) {
         // the solution is undefined (the caller handles the singularity)
         view(solution, number_of_rhs * dimension).fill(std::numeric_limits<double>::quiet_NaN());
         return;
      }
      // copy the rhs block into the solution block (overwritten by smf); both are column-major with leading dimension n
      if (solution != rhs) {
         std::copy(rhs, rhs + number_of_rhs * dimension, solution);
      }
      const int status = smf_ipm_solve(this->session, SMF_SOLVE_FULL, static_cast<int>(number_of_rhs), solution,
         static_cast<int>(dimension), &this->control, nullptr);
      if (status != SMF_OK) {
         throw std::runtime_error("smf could not solve the linear system");
      }
   }

   std::optional<size_t> SMFSolver::number_factor_entries() const {
      return static_cast<size_t>(this->info.num_factor);
   }

   std::optional<size_t> SMFSolver::number_delayed_pivots() const {
      return static_cast<size_t>(this->info.num_delay);
   }

   Inertia SMFSolver::get_inertia() const {
      if (this->inexact_inertia) {
         return {0, 0, this->linear_system.dimension};
      }
      return {static_cast<size_t>(this->info.num_pos), static_cast<size_t>(this->info.num_neg),
         static_cast<size_t>(this->info.num_zero)};
   }

   size_t SMFSolver::number_negative_eigenvalues() const {
      return this->get_inertia().negative;
   }

   bool SMFSolver::matrix_is_singular() const {
      return (0 < this->get_inertia().zero);
   }

   size_t SMFSolver::rank() const {
      return this->linear_system.dimension - this->get_inertia().zero;
   }

   bool SMFSolver::increase_pivoting_tolerance() {
      const auto new_tolerance = this->pivoting_tolerance_schedule.increase(this->control.u);
      if (!new_tolerance.has_value()) {
         return false;
      }
      DEBUG << "Increasing the smf pivoting tolerance from " << this->control.u << " to " << *new_tolerance << '\n';
      this->control.u = *new_tolerance;
      return true;
   }

   LinearSystem& SMFSolver::get_linear_system() {
      return this->linear_system;
   }

   COOLinearSystem& SMFSolver::get_coo_linear_system() {
      return this->linear_system;
   }

   // protected member functions

   void SMFSolver::compute_csc_pattern() {
      const size_t dimension = this->linear_system.dimension;
      const size_t number_nonzeros = this->linear_system.number_nonzeros;
      // 0-based position of a COO entry in the lower triangle
      const int indexing = this->linear_system.get_solver_indexing();
      const auto lower_row = [&](size_t index) {
         return static_cast<size_t>(std::max(this->linear_system.matrix_row_indices[index],
            this->linear_system.matrix_column_indices[index]) - indexing);
      };
      const auto lower_column = [&](size_t index) {
         return static_cast<size_t>(std::min(this->linear_system.matrix_row_indices[index],
            this->linear_system.matrix_column_indices[index]) - indexing);
      };

      // group the COO entries by column (counting sort)
      std::vector<size_t> column_starts(dimension + 1, 0);
      for (size_t index = 0; index < number_nonzeros; ++index) {
         ++column_starts[lower_column(index) + 1];
      }
      for (size_t column = 0; column < dimension; ++column) {
         column_starts[column + 1] += column_starts[column];
      }
      std::vector<size_t> next_position(column_starts.begin(), column_starts.end() - 1);
      std::vector<size_t> entries(number_nonzeros);
      for (size_t index = 0; index < number_nonzeros; ++index) {
         entries[next_position[lower_column(index)]++] = index;
      }

      // merge the duplicate entries. row_position: position in the CSC arrays of the last entry with a given row. It
      // belongs to the current column if it is not smaller than the start of the column
      constexpr size_t no_position = std::numeric_limits<size_t>::max();
      std::vector<size_t> row_position(dimension, no_position);
      this->row_indices.clear();
      this->column_pointers[0] = 0;
      for (size_t column = 0; column < dimension; ++column) {
         const size_t column_start = this->row_indices.size();
         for (size_t position = column_starts[column]; position < column_starts[column + 1]; ++position) {
            const size_t index = entries[position];
            const size_t row = lower_row(index);
            size_t& csc_position = row_position[row];
            if (csc_position == no_position || csc_position < column_start) {
               csc_position = this->row_indices.size();
               this->row_indices.push_back(static_cast<int>(row));
            }
            this->coo_to_csc[index] = csc_position;
         }
         this->column_pointers[column + 1] = static_cast<int>(this->row_indices.size());
      }
      this->values.resize(this->row_indices.size());
   }
} // namespace
