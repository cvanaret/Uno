// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_EVALUATIONS_H
#define UNO_EVALUATIONS_H

#include <memory>
#include "linear_algebra/Vector.hpp"
#include "model/EvaluationContext.hpp"
#include "tools/Infinity.hpp"

namespace uno {
   // forward declaration
   class Model;

   // evaluations of the model at a point, and the evaluation context of the point (see EvaluationContext)
   class Evaluations {
   public:
      double objective{Inf};
      Vector<double> constraints;
      Vector<double> objective_gradient;
      Vector<double> jacobian_values;

      // flags to perform lazy computations
      bool is_objective_computed{false};
      bool are_constraints_computed{false};
      bool is_objective_gradient_computed{false};
      bool is_jacobian_computed{false};
      // false after a termination request: the user functions must not be called again (e.g. by the postprocessing of
      // the solution), only the cached values may be used
      bool may_call_user_functions{true};

      explicit Evaluations(const Model& model);
      // the values and the flags are copied, but not the context: each Evaluations object keeps its own context. Since a
      // context may be reused for another point, evaluating the copied point in it is correct
      Evaluations(const Evaluations& other);
      Evaluations(Evaluations&& other) noexcept = default;
      Evaluations& operator=(const Evaluations& other);
      Evaluations& operator=(Evaluations&& other) noexcept = default;

      // evaluation context of the point, created by the model upon first use. The model must be the one used for all
      // the evaluations of this object (or a model that forwards its contexts to it, e.g. ScaledModel)
      [[nodiscard]] EvaluationContext& get_context(const Model& model);

      void evaluate_objective(const Model& model, const Vector<double>& primals);
      void evaluate_constraints(const Model& model, const Vector<double>& primals);
      void evaluate_objective_gradient(const Model& model, const Vector<double>& primals);
      void evaluate_jacobian(const Model& model, const Vector<double>& primals);

      void add_jacobian_vector_product(const Model& model, View<const double> vector, View<double> result) const;
      void add_jacobian_transposed_vector_product(const Model& model, View<const double> vector, View<double> result) const;

      // reset the evaluation flags
      void reset();

   private:
      std::unique_ptr<EvaluationContext> context{};

      void copy_values(const Evaluations& other);
   };
} // namespace

#endif // UNO_EVALUATIONS_H