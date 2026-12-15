// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_EVALUATIONCONTEXT_H
#define UNO_EVALUATIONCONTEXT_H

#include <stdexcept>

namespace uno {
   // Workspace in which a model evaluates its functions and derivatives (like the EvalWorkspace of ASL2).
   // Each Evaluations object (one per point that Uno holds, e.g. the current and the trial iterates) owns a context, in
   // which its point is evaluated. A model can therefore keep the intermediate results of a point (e.g. the forward
   // sweep of automatic differentiation, a simulation) in its context, while other points are evaluated in other
   // contexts: e.g. the Hessian-vector products at the current iterate after the evaluation of a trial iterate.
   // A context is not bound to a point: it may be reused for another point (e.g. the next trial iterate), and copying
   // Evaluations copies the values but not the context, so a copied point (e.g. an accepted trial iterate) may be
   // evaluated in a context that holds the results of another point. A model must check whether the point is new, and
   // must not assume that it is the same as in the previous evaluation in the context.
   // The contexts are destroyed before the solve returns.
   // A model creates its own contexts (Model::create_evaluation_context) and receives only those: it may downcast them
   // to its own type. A model without state uses the base class.
   class EvaluationContext {
   public:
      EvaluationContext() = default;
      virtual ~EvaluationContext() = default;

      // a context is the workspace of a point: it is neither copied nor moved (the evaluations that own it are)
      EvaluationContext(const EvaluationContext&) = delete;
      EvaluationContext& operator=(const EvaluationContext&) = delete;
      EvaluationContext(EvaluationContext&&) = delete;
      EvaluationContext& operator=(EvaluationContext&&) = delete;
   };

   // the context of a model, downcast to its type. A model receives only the contexts it created: a context of another
   // type means that a model wrapper does not forward create_evaluation_context to the model it wraps
   template <typename ModelContext>
   ModelContext& downcast_context(EvaluationContext& context) {
      auto* model_context = dynamic_cast<ModelContext*>(&context);
      if (model_context == nullptr) {
         throw std::logic_error("The evaluation context was not created by the model: a model wrapper does not forward "
            "create_evaluation_context to the model it wraps");
      }
      return *model_context;
   }
} // namespace

#endif // UNO_EVALUATIONCONTEXT_H
