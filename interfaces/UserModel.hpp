// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_USERMODEL_H
#define UNO_USERMODEL_H

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>
#include "C/Uno_C_API.h"
#include "linear_algebra/Vector.hpp"
#include "optimization/ProblemType.hpp"

namespace uno {
   // returns the position of the first entry of a sparsity pattern (indices in base_indexing) that lies outside
   // [0, number_rows) x [0, number_columns) once shifted to 0-based indexing, or nullopt if all entries are in range
   // checks that index - base_indexing lies in [0, dimension). The comparison with base_indexing comes before the shift,
   // which would overflow for indices close to INT32_MIN
   inline bool is_valid_index(uno_int index, uno_int base_indexing, uno_int dimension) {
      return base_indexing <= index && index - base_indexing < dimension;
   }

   inline std::optional<size_t> find_out_of_range_entry(const uno_int* row_indices, const uno_int* column_indices,
         size_t number_nonzeros, uno_int number_rows, uno_int number_columns, uno_int base_indexing) {
      for (size_t nonzero_index = 0; nonzero_index < number_nonzeros; ++nonzero_index) {
         if (!is_valid_index(row_indices[nonzero_index], base_indexing, number_rows) ||
               !is_valid_index(column_indices[nonzero_index], base_indexing, number_columns)) {
            return nonzero_index;
         }
      }
      return std::nullopt;
   }

   // a sparsity pattern in coordinate format (0-based indices) whose duplicate entries are merged: the values of the
   // duplicates of an entry are summed, as is customary for the coordinate format. The unique entries keep the order of
   // their first occurrence, so that a pattern without duplicates is left unchanged. The subproblem solvers (e.g. BQPD,
   // HiGHS) and the function scaling require a pattern without duplicates
   class MergedSparsity {
   public:
      MergedSparsity(const std::vector<uno_int>& row_indices, const std::vector<uno_int>& column_indices,
            size_t number_entries) {
         // sort the entries by (row, column, position) to find the groups of duplicates
         std::vector<size_t> permutation(number_entries);
         std::iota(permutation.begin(), permutation.end(), size_t(0));
         std::sort(permutation.begin(), permutation.end(), [&](size_t first, size_t second) {
            if (row_indices[first] != row_indices[second]) {
               return row_indices[first] < row_indices[second];
            }
            if (column_indices[first] != column_indices[second]) {
               return column_indices[first] < column_indices[second];
            }
            return first < second;
         });
         // first occurrence of the group of each entry
         std::vector<size_t> first_occurrence(number_entries);
         bool has_duplicates = false;
         for (size_t sorted_index = 0; sorted_index < number_entries; ++sorted_index) {
            const size_t entry = permutation[sorted_index];
            if (0 < sorted_index) {
               const size_t previous_entry = permutation[sorted_index - 1];
               if (row_indices[entry] == row_indices[previous_entry] &&
                     column_indices[entry] == column_indices[previous_entry]) {
                  first_occurrence[entry] = first_occurrence[previous_entry];
                  has_duplicates = true;
                  continue;
               }
            }
            first_occurrence[entry] = entry;
         }
         // the unique entries, in the order of their first occurrence
         this->destinations.resize(number_entries);
         for (size_t entry = 0; entry < number_entries; ++entry) {
            if (first_occurrence[entry] == entry) {
               this->destinations[entry] = this->row_indices.size();
               this->row_indices.push_back(row_indices[entry]);
               this->column_indices.push_back(column_indices[entry]);
            }
            else {
               // the first occurrence comes earlier: its destination is known
               this->destinations[entry] = this->destinations[first_occurrence[entry]];
            }
         }
         if (!has_duplicates) {
            this->destinations.clear();
         }
      }

      [[nodiscard]] bool has_duplicates() const {
         return !this->destinations.empty();
      }

      [[nodiscard]] size_t number_unique_entries() const {
         return this->row_indices.size();
      }

      // sums the values of the entries (one per entry of the original pattern) into the unique entries
      void merge(const double* values, double* merged_values) const {
         std::fill(merged_values, merged_values + this->number_unique_entries(), 0.);
         for (size_t entry = 0; entry < this->destinations.size(); ++entry) {
            merged_values[this->destinations[entry]] += values[entry];
         }
      }

      std::vector<uno_int> row_indices{}; // unique entries
      std::vector<uno_int> column_indices{}; // unique entries

   private:
      std::vector<size_t> destinations{}; // entry of the original pattern -> unique entry (empty without duplicates)
   };

   // UserModel contains the description of the model provided by the user
   template <typename Objective, typename ObjectiveGradient, typename Constraints, typename Jacobian,
      typename JacobianOperator, typename JacobianTransposedOperator, typename Hessian, typename HessianOperator,
      typename DoubleVector, typename UserDataType>
   class UserModel {
   public:
      UserModel(ProblemType problem_type, uno_int number_variables, uno_int base_indexing):
            problem_type(problem_type),
            base_indexing(base_indexing),
            number_variables(number_variables) {
      }

      const ProblemType problem_type; // declared by the user
      const uno_int base_indexing; // 0 for C-style indexing, 1 for Fortran-style indexing
      std::string name{}; // model name (used e.g. in logs and KKT system dumps); empty falls back to the interface default

      // variables
      const uno_int number_variables;
      DoubleVector variables_lower_bounds{};
      DoubleVector variables_upper_bounds{};

      // objective
      Objective objective_function{};
      ObjectiveGradient objective_gradient{};

      // constraints
      uno_int number_constraints{0};
      Constraints constraint_functions{};
      DoubleVector constraints_lower_bounds{};
      DoubleVector constraints_upper_bounds{};
      uno_int number_jacobian_nonzeros{0};
      std::vector<uno_int> jacobian_row_indices{};
      std::vector<uno_int> jacobian_column_indices{};
      Jacobian jacobian{};
      JacobianOperator jacobian_operator{};
      JacobianTransposedOperator jacobian_transposed_operator{};

      // Hessian
      std::optional<uno_int> number_hessian_nonzeros{};
      // lower ('L') or upper ('U')
      char hessian_triangular_part{}; // default is empty
      std::vector<uno_int> hessian_row_indices{};
      std::vector<uno_int> hessian_column_indices{};
      Hessian lagrangian_hessian{};
      HessianOperator lagrangian_hessian_operator{};
      uno_int lagrangian_sign_convention{UNO_MULTIPLIER_NEGATIVE}; // Uno's default

      // User data
      UserDataType user_data{};

      // Optimization sense
      uno_int optimization_sense{UNO_MINIMIZE};

      // initial iterate
      DoubleVector initial_primal_iterate{};
      DoubleVector initial_dual_iterate{};

      // returns a description of the first missing element of the model (nullopt if the model is complete): an
      // incomplete model would silently be evaluated as zero functions or derivatives
      [[nodiscard]] std::optional<std::string> find_missing_element() const {
         if (!is_set(this->objective_function) && !is_set(this->constraint_functions)) {
            return "Please specify at least an objective or constraints.";
         }
         if (is_set(this->objective_function) && !is_set(this->objective_gradient)) {
            return "The objective gradient is missing.";
         }
         if (0 < this->number_constraints && !is_set(this->constraint_functions)) {
            return "The constraint functions are missing.";
         }
         if (0 < this->number_constraints && 0 < this->number_jacobian_nonzeros && !is_set(this->jacobian)) {
            return "The constraint Jacobian is missing.";
         }
         // the Hessian may be provided as an operator only (matrix-free). The Jacobian is always required as a matrix:
         // the Jacobian operators are not a substitute, since all the ingredients of Uno use the Jacobian matrix
         if (0 < this->number_hessian_nonzeros.value_or(0) && !is_set(this->lagrangian_hessian) &&
               !is_set(this->lagrangian_hessian_operator)) {
            return "The Lagrangian Hessian is missing.";
         }
         return std::nullopt;
      }

      // returns a description of the first invalid element of the model, if any: a NaN bound, a lower bound greater than
      // the upper bound, a lower bound of +inf or an upper bound of -inf (a bound whose magnitude is at least
      // UNO_INFINITY is infinite), or a component of the initial point (primal or dual) that is not finite. Indices
      // follow the base indexing of the model
      [[nodiscard]] std::optional<std::string> find_invalid_element() const {
         if (std::optional<std::string> invalid_bounds = this->find_invalid_bounds(this->variables_lower_bounds,
               this->variables_upper_bounds, this->number_variables, "variable")) {
            return invalid_bounds;
         }
         if (std::optional<std::string> invalid_bounds = this->find_invalid_bounds(this->constraints_lower_bounds,
               this->constraints_upper_bounds, this->number_constraints, "constraint")) {
            return invalid_bounds;
         }
         if (std::optional<std::string> invalid_component = this->find_non_finite_component(this->initial_primal_iterate,
               this->number_variables, "initial primal point")) {
            return invalid_component;
         }
         return this->find_non_finite_component(this->initial_dual_iterate, this->number_constraints, "initial dual point");
      }

   private:
      [[nodiscard]] std::optional<std::string> find_invalid_bounds(const DoubleVector& lower_bounds,
            const DoubleVector& upper_bounds, uno_int number_elements, const char* element) const {
         for (uno_int index = 0; index < number_elements; ++index) {
            const double lower_bound = lower_bounds[static_cast<size_t>(index)];
            const double upper_bound = upper_bounds[static_cast<size_t>(index)];
            if (std::isnan(lower_bound) || std::isnan(upper_bound) || UNO_INFINITY <= lower_bound ||
                  upper_bound <= -UNO_INFINITY || upper_bound < lower_bound) {
               std::string description = std::string("The ") + element + " " + std::to_string(index + this->base_indexing);
               if (std::isnan(lower_bound) || std::isnan(upper_bound)) {
                  return description + " has a NaN bound.";
               }
               if (UNO_INFINITY <= lower_bound) {
                  return description + " has a lower bound of +inf.";
               }
               if (upper_bound <= -UNO_INFINITY) {
                  return description + " has an upper bound of -inf.";
               }
               return description + " has a lower bound (" + std::to_string(lower_bound) +
                  ") greater than its upper bound (" + std::to_string(upper_bound) + ").";
            }
         }
         return std::nullopt;
      }

      [[nodiscard]] std::optional<std::string> find_non_finite_component(const DoubleVector& point, uno_int dimension,
            const char* point_name) const {
         for (uno_int index = 0; index < dimension && static_cast<size_t>(index) < point.size(); ++index) {
            if (!std::isfinite(point[static_cast<size_t>(index)])) {
               return std::string("The component ") + std::to_string(index + this->base_indexing) + " of the " +
                  point_name + " is not finite.";
            }
         }
         return std::nullopt;
      }

      // a callback is a function pointer (C) or an optional function (Python)
      template <typename Callback>
      static bool is_set(const Callback& callback) {
         if constexpr (std::is_pointer_v<Callback>) {
            return callback != nullptr;
         }
         else {
            return callback.has_value();
         }
      }
   };
} // namespace

#endif // UNO_USERMODEL_H