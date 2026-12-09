// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_USERMODEL_H
#define UNO_USERMODEL_H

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

   private:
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