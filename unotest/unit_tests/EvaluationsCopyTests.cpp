// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "optimization/Evaluations.hpp"

using namespace uno;

namespace {
   DenseTestModel create_model() {
      return DenseTestModel("copy", 1, 0, ProblemType::LINEAR,
         [](const Vector<double>& x) { return x[0]; },
         [](const Vector<double>&, Vector<double>& g) { g[0] = 1.; },
         [](const Vector<double>&, Vector<double>&) { },
         [](const Vector<double>&, double*) { },
         [](const Vector<double>&, double, const Vector<double>&, double*) { },
         {0.}, {1.}, {}, {}, {0.5});
   }
} // namespace

// the copies keep the termination flag: after a termination request, a copy must not call the user functions either
TEST(Evaluations, CopiesKeepTheTerminationFlag) {
   const DenseTestModel model = create_model();
   Evaluations evaluations(model);
   evaluations.may_call_user_functions = false;

   const Evaluations copy(evaluations);
   EXPECT_FALSE(copy.may_call_user_functions);

   Evaluations assigned(model);
   ASSERT_TRUE(assigned.may_call_user_functions);
   assigned = evaluations;
   EXPECT_FALSE(assigned.may_call_user_functions);
}

// the copies do not share the context: each Evaluations object keeps its own
TEST(Evaluations, CopiesDoNotShareTheContext) {
   const DenseTestModel model = create_model();
   Evaluations evaluations(model);
   EvaluationContext& context = evaluations.get_context(model);
   Evaluations copy(evaluations);
   EXPECT_NE(&copy.get_context(model), &context);
   Evaluations assigned(model);
   EvaluationContext& assigned_context = assigned.get_context(model);
   assigned = evaluations;
   EXPECT_EQ(&assigned.get_context(model), &assigned_context);
}
