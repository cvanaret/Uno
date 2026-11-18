// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include "../interfaces/C/Uno_C_API.h"

namespace py = pybind11;

namespace uno {
   void define_Constants(py::module& module) {
      // Optimization sense
      module.attr("MINIMIZE") = UNO_MINIMIZE;
      module.attr("MAXIMIZE") = UNO_MAXIMIZE;

      // Lagrange multiplier sign convention
      module.attr("MULTIPLIER_POSITIVE") = UNO_MULTIPLIER_POSITIVE;
      module.attr("MULTIPLIER_NEGATIVE") = UNO_MULTIPLIER_NEGATIVE;

      // Problem type: "LP" = linear, "QP" = quadratic, "NLP" = nonlinear
      module.attr("PROBLEM_LINEAR") = UNO_PROBLEM_LINEAR;
      module.attr("PROBLEM_QUADRATIC") = UNO_PROBLEM_QUADRATIC;
      module.attr("PROBLEM_NONLINEAR") = UNO_PROBLEM_NONLINEAR;

      // Base indexing style: 0-based (C) or 1-based (Fortran)
      module.attr("ZERO_BASED_INDEXING") = UNO_ZERO_BASED_INDEXING;
      module.attr("ONE_BASED_INDEXING") = UNO_ONE_BASED_INDEXING;

      // Triangular part: 'L' = lower, 'U' = upper
      module.attr("LOWER_TRIANGLE") = UNO_LOWER_TRIANGLE;
      module.attr("UPPER_TRIANGLE") = UNO_UPPER_TRIANGLE;

      // Maximum number of characters of a string passed to or returned by Uno
      // an enumerator: cast, since pybind11 cannot convert an unregistered enum type
      module.attr("MAX_STRING_LENGTH") = static_cast<uno_int>(UNO_MAX_STRING_LENGTH);

      // Optimization status
      module.attr("SUCCESS") = UNO_SUCCESS;
      module.attr("ITERATION_LIMIT") = UNO_ITERATION_LIMIT;
      module.attr("TIME_LIMIT") = UNO_TIME_LIMIT;
      module.attr("EVALUATION_ERROR") = UNO_EVALUATION_ERROR;
      module.attr("ALGORITHMIC_ERROR") = UNO_ALGORITHMIC_ERROR;
      module.attr("USER_TERMINATION") = UNO_USER_TERMINATION;
      module.attr("USER_INTERRUPTION") = UNO_USER_INTERRUPTION;
      module.attr("STAGNATION") = UNO_STAGNATION;

      // Iterate status
      module.attr("NOT_OPTIMAL") = UNO_NOT_OPTIMAL;
      module.attr("FEASIBLE_KKT_POINT") = UNO_FEASIBLE_KKT_POINT;
      module.attr("FEASIBLE_FJ_POINT") = UNO_FEASIBLE_FJ_POINT;
      module.attr("INFEASIBLE_STATIONARY_POINT") = UNO_INFEASIBLE_STATIONARY_POINT;
      module.attr("FEASIBLE_SMALL_STEP") = UNO_FEASIBLE_SMALL_STEP;
      module.attr("INFEASIBLE_SMALL_STEP") = UNO_INFEASIBLE_SMALL_STEP;
      module.attr("DIVERGING_ITERATE") = UNO_DIVERGING_ITERATE;
      module.attr("UNBOUNDED_OBJECTIVE") = UNO_UNBOUNDED_OBJECTIVE;

      // current Uno version
      module.attr("VERSION_MAJOR") = UNO_VERSION_MAJOR;
      module.attr("VERSION_MINOR") = UNO_VERSION_MINOR;
      module.attr("VERSION_PATCH") = UNO_VERSION_PATCH;
   }
} // namespace