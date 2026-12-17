// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <gtest/gtest.h>
#include <stdexcept>
#include "model/EvaluationContext.hpp"

using namespace uno;

namespace {
   class ModelContext final: public EvaluationContext { };
} // namespace

TEST(EvaluationContext, DowncastToTheContextOfTheModel) {
   ModelContext context;
   EvaluationContext& base = context;
   EXPECT_EQ(&downcast_context<ModelContext>(base), &context);
}

// a context that was not created by the model (e.g. a wrapper that does not forward create_evaluation_context) is
// detected, instead of being used with the wrong type
TEST(EvaluationContext, DowncastOfAnotherContextThrows) {
   EvaluationContext context;
   EXPECT_THROW(static_cast<void>(downcast_context<ModelContext>(context)), std::logic_error);
}
