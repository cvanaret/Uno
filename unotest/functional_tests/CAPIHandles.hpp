// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The creation functions of the C API return a status code and write the handle into their last argument. These
// helpers return the handle (nullptr if the creation failed), for the tests that are not about the creation itself

#ifndef UNO_CAPIHANDLES_H
#define UNO_CAPIHANDLES_H

#include "../../interfaces/C/Uno_C_API.h"

namespace uno::capi_test {
   inline uno_solver* new_solver() {
      uno_solver* solver{nullptr};
      uno_create_solver(&solver);
      return solver;
   }

   inline uno_model* new_model(uno_int problem_type, uno_int number_variables, const double* variables_lower_bounds,
         const double* variables_upper_bounds, uno_int base_indexing) {
      uno_model* model{nullptr};
      uno_create_model(problem_type, number_variables, variables_lower_bounds, variables_upper_bounds, base_indexing,
         &model);
      return model;
   }

   inline uno_model* new_unconstrained_model(uno_int problem_type, uno_int number_variables, uno_int base_indexing) {
      uno_model* model{nullptr};
      uno_create_unconstrained_model(problem_type, number_variables, base_indexing, &model);
      return model;
   }
} // namespace

#endif // UNO_CAPIHANDLES_H
