// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_SOLVERWORKSPACE_H
#define UNO_SOLVERWORKSPACE_H

namespace uno {
   // forward declarations
   class Evaluations;
   class Iterate;
   class Subproblem;
   template <typename ElementType>
   class Vector;

   class SolverWorkspace {
   public:
      SolverWorkspace() = default;
      virtual ~SolverWorkspace() = default;

      [[nodiscard]] virtual double compute_hessian_quadratic_form(const Subproblem& subproblem, const Iterate& current_iterate,
         const Vector<double>& vector, Evaluations& current_evaluations) const = 0;
   };
} // namespace

#endif // UNO_SOLVERWORKSPACE_H