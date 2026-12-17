// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_HESSIANMODEL_H
#define UNO_HESSIANMODEL_H

#include <cstddef>
#include <string>
#include <string_view>
#include "../interfaces/C/uno_int.h"
#include "linear_algebra/View.hpp"

namespace uno {
   // forward declarations
   class Evaluations;
   class Iterate;
   class Statistics;
   template <typename ElementType>
   class Vector;

   class HessianModel {
   public:
      explicit HessianModel(const std::string_view name): name(name) { }
      virtual ~HessianModel() = default;

      size_t evaluation_count{0};
      const std::string name;

      [[nodiscard]] virtual bool has_hessian_operator() const = 0;
      [[nodiscard]] virtual bool has_hessian_matrix() const = 0;
      [[nodiscard]] virtual bool has_curvature() const = 0;
      [[nodiscard]] virtual size_t number_nonzeros() const = 0;
      virtual void compute_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const = 0;
      [[nodiscard]] virtual bool is_positive_definite() const = 0;

      virtual void initialize_statistics(Statistics& statistics) const = 0;
      virtual void notify_trial_iterate(Statistics& statistics, const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) = 0;
      virtual void evaluate_hessian(Statistics& statistics, const Vector<double>& primal_variables, double objective_multiplier,
         const Vector<double>& constraint_multipliers, View<double> hessian_values, Evaluations& evaluations) = 0;
      virtual void compute_hessian_vector_product(View<const double> x, View<const double> vector, double objective_multiplier,
         const Vector<double>& constraint_multipliers, View<double> result, Evaluations& evaluations) = 0;
      // discard the information accumulated by an approximation (quasi-Newton memory). Returns true if the
      // approximation changed
      virtual bool reset_approximation() { return false; }
   };
} // namespace

#endif // UNO_HESSIANMODEL_H