// Copyright (c) 2026 Alexis Montoison and Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_C_API_H
#define UNO_C_API_H

#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#include "uno_int.h"

// the functions of the C API do not throw exceptions: their declarations are "noexcept" for C++ callers
#ifdef __cplusplus
#define UNO_NOEXCEPT noexcept
#else
#define UNO_NOEXCEPT
#endif

// the functions of the C API are the only symbols exported by the Uno shared library (libuno.so, libuno.dylib, uno.dll).
// UNO_BUILDING_LIBRARY is defined only when Uno itself is compiled: a program that uses Uno has nothing to define
#if defined(_WIN32) || defined(__CYGWIN__)
#if defined(UNO_BUILDING_LIBRARY)
#define UNO_API __declspec(dllexport)
#else
#define UNO_API
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define UNO_API __attribute__((visibility("default")))
#else
#define UNO_API
#endif

#ifdef __cplusplus
extern "C" {
#endif
   // The integer constants are enumerators: they are constant expressions in C (e.g. case labels) and define no
   // symbol. The functions take and return them as uno_int.

   // Optimization sense
   enum uno_optimization_sense {
      UNO_MINIMIZE = 1,
      UNO_MAXIMIZE = -1,
   };

   // Lagrange multiplier sign convention
   enum uno_multiplier_sign_convention {
      UNO_MULTIPLIER_POSITIVE = 1,
      UNO_MULTIPLIER_NEGATIVE = -1,
   };

   // Problem type: linear, quadratic or nonlinear problem
   enum uno_problem_type {
      UNO_PROBLEM_LINEAR = 0,
      UNO_PROBLEM_QUADRATIC = 1,
      UNO_PROBLEM_NONLINEAR = 2,
   };

   // Base indexing style: 0-based (C) or 1-based (Fortran)
   enum uno_base_indexing {
      UNO_ZERO_BASED_INDEXING = 0,
      UNO_ONE_BASED_INDEXING = 1,
   };

   // Triangular part: 'L' = lower, 'U' = upper (the character codes, passed as uno_int)
   enum uno_triangular_part {
      UNO_LOWER_TRIANGLE = 'L',
      UNO_UPPER_TRIANGLE = 'U',
   };

   // Maximum number of characters (excluding the null terminator) of a string passed to or returned by Uno: option
   // names and values, option file names, preset names, model names and the method description. A longer string is
   // rejected (Uno reads at most UNO_MAX_STRING_LENGTH + 1 characters of it, so it is safe even if the string is not
   // null-terminated), and every string returned by Uno has at most UNO_MAX_STRING_LENGTH characters: a buffer of
   // UNO_MAX_STRING_LENGTH + 1 characters can hold any of them.
   // An enumerator rather than a static const object, so that it is a constant expression in C (e.g. the size of a
   // file-scope array) and defines no symbol
   enum uno_string_limits { UNO_MAX_STRING_LENGTH = 4095 };

   // Bounds (of the variables and of the constraints) whose magnitude is at least UNO_INFINITY are infinite: a lower
   // bound <= -UNO_INFINITY is -inf and an upper bound >= UNO_INFINITY is +inf (IEEE infinities are accepted too).
   // A preprocessor macro, since a double constant cannot be an enumerator
#define UNO_INFINITY 1e20

   // Option type: 0 = integer, 1 = double, 2 = boolean, 3 = string, -1 = not found
   enum uno_option_type {
      UNO_OPTION_TYPE_INTEGER = 0,
      UNO_OPTION_TYPE_DOUBLE = 1,
      UNO_OPTION_TYPE_BOOL = 2,
      UNO_OPTION_TYPE_STRING = 3,
      UNO_OPTION_TYPE_NOT_FOUND = -1,
   };

   // Status codes returned by the functions of the C API (0 upon success). Each function lists the codes it can return.
   // uno_status_message gives a description of a code. The optimization itself (success, iteration limit, ...) is
   // described by the optimization and solution statuses below, not by a status code.
   enum uno_status {
      UNO_STATUS_SUCCESS = 0,
      UNO_STATUS_INVALID_ARGUMENT = 1, // null handle, null pointer or invalid number of elements
      UNO_STATUS_INVALID_INDEX = 2, // the index (of a variable, a constraint, an option or a component of the result) is
      // not valid
      UNO_STATUS_INVALID_VALUE = 3, // the value is not valid (optimization sense, sign convention, Hessian triangle,
      // option value, preset, model name, ...)
      UNO_STATUS_NOT_FOUND = 4, // no option has this name
      UNO_STATUS_WRONG_TYPE = 5, // the option exists, but has a different type
      UNO_STATUS_INVALID_FILE = 6, // the option file cannot be opened or is malformed
      UNO_STATUS_NOT_SET = 7, // the option has no value: no default value, and set neither by the user nor by the
      // preset. With the "auto" preset, the options set by the preset (e.g. globalization_mechanism) have no value until
      // the solve: uno_optimize picks them depending on the model. Likewise, linear_solver has no value until the solve
      // (unless it is set): uno_optimize picks it once all the options (e.g. libhsl_path) are known
      UNO_STATUS_NOT_AVAILABLE = 8, // no result: no optimization yet, or uno_optimize failed. This is not an error: no
      // message is printed, so this status can be used to check whether a result is available
      UNO_STATUS_INVALID_MODEL = 9, // the model is incomplete (no objective nor constraints, or a missing callback) or
      // invalid (a NaN bound, a lower bound greater than the upper bound, a lower bound of +inf, an upper bound of -inf,
      // or a component of the initial primal or dual point that is not finite)
      UNO_STATUS_INVALID_OPTIONS = 10, // the options cannot be resolved (e.g. the "auto" preset without any subproblem
      // solver available, or with a libhsl_path that cannot be loaded)
      UNO_STATUS_BUSY = 11, // the solver is in use by an optimization in progress (e.g. called from one of its callbacks)
      UNO_STATUS_ERROR = 12, // any other error (e.g. out of memory)
   };

   // Optimization status
   enum uno_optimization_status {
      UNO_OPTIMIZATION_SUCCESS = 0,
      UNO_OPTIMIZATION_ITERATION_LIMIT = 1,
      UNO_OPTIMIZATION_TIME_LIMIT = 2,
      UNO_OPTIMIZATION_EVALUATION_ERROR = 3,
      UNO_OPTIMIZATION_ALGORITHMIC_ERROR = 4,
      UNO_OPTIMIZATION_USER_TERMINATION = 5,
      UNO_OPTIMIZATION_USER_INTERRUPTION = 6,
      // Uno cannot make progress (round-off steps or too small trust region) before a solution could be certified. The
      // solution status (UNO_SOLUTION_FEASIBLE_SMALL_STEP or UNO_SOLUTION_INFEASIBLE_SMALL_STEP) tells whether the final
      // iterate is feasible
      UNO_OPTIMIZATION_STAGNATION = 7,
   };

   // Solution status
   enum uno_solution_status {
      UNO_SOLUTION_NOT_OPTIMAL = 0,
      UNO_SOLUTION_FEASIBLE_KKT_POINT = 1, // feasible stationary point
      UNO_SOLUTION_FEASIBLE_FJ_POINT = 2, // stationary point without constraint qualification
      UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT = 3, // infeasible stationary point of constraint violation
      UNO_SOLUTION_FEASIBLE_SMALL_STEP = 4,
      UNO_SOLUTION_INFEASIBLE_SMALL_STEP = 5,
      UNO_SOLUTION_DIVERGING_ITERATE = 6,
      UNO_SOLUTION_UNBOUNDED_OBJECTIVE = 7,
   };

   // current Uno version (preprocessor macros: the version can be tested with #if)
#define UNO_VERSION_MAJOR 3
#define UNO_VERSION_MINOR 0
#define UNO_VERSION_PATCH 0

   // opaque handles of an optimization model, of a Uno solver, of an iterate (passed to the solver callbacks) and of an
   // evaluation context (passed to the evaluation callbacks)
   typedef struct uno_model uno_model;
   typedef struct uno_solver uno_solver;
   typedef struct uno_iterate uno_iterate;
   typedef struct uno_evaluation_context uno_evaluation_context;

   // Evaluation contexts
   // Uno evaluates the model in evaluation contexts: the points it holds at the same time (e.g. the current iterate and
   // the trial iterate) are evaluated in different contexts, and the evaluation callbacks receive the context of the
   // evaluated point right before "user_data". The callbacks can keep the quantities computed at a point in its context
   // (e.g. a simulation, or subexpressions common to several functions), so that the evaluation of a trial iterate does
   // not overwrite those of the current iterate.
   // - a workspace (any object of the user) can be attached to a context with uno_evaluation_context_set_workspace and
   //   retrieved with uno_evaluation_context_get_workspace. It is NULL in a new context: e.g. allocate it at the first
   //   evaluation in the context.
   // - the callbacks must check whether "x" is new: a context is not bound to a point. It may be reused for another
   //   point (e.g. the next trial iterate), and a point copied by Uno (e.g. an accepted trial iterate, or an iterate to
   //   which Uno reverts) may be evaluated in a context that holds the quantities of another point. The quantities
   //   stored in the workspace are therefore valid only if "x" is the point at which they were computed: compare "x"
   //   with the point stored in the workspace, and recompute the quantities if "x" is new. The order in which the
   //   callbacks are called is not specified: a given quantity (e.g. the Jacobian) may not be computed yet. A robust
   //   pattern is to mark all the stored quantities invalid when "x" differs from the stored point, and to mark each
   //   one valid once it is computed successfully.
   // - the other inputs (the objective multiplier, the multipliers, or the vector of the operators) may change while
   //   "x" does not.
   // - Uno destroys its contexts before uno_optimize returns: the workspace of a context (if not NULL) is then passed to
   //   the workspace destructor of the model (uno_set_evaluation_workspace_destructor), if any, with the user data. Since
   //   the optimization works on a copy of the model, the destructor and the user data are those of the model when
   //   uno_optimize was called.
   // "x" and the context are owned by Uno and are valid only during the call: copy "x" if needed.

   // - takes as inputs a vector "x" of size "number_variables", the evaluation context "context" and an object
   // "user_data", and stores the objective value of "x" in "objective_value".
   // - returns 0 if the evaluation succeeded, a positive integer if it failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_objective_callback)(uno_int number_variables, const double* x, double* objective_value,
      uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", the evaluation context "context" and an object
   // "user_data", and stores the constraint values at "x" in the vector "constraint_values" of size "number_constraints".
   // - returns 0 if the evaluations succeeded, a positive integer if they failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_constraints_callback)(uno_int number_variables, uno_int number_constraints, const double* x,
      double* constraint_values, uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", the evaluation context "context" and an object
   // "user_data", and stores the dense objective gradient at "x" in the vector "gradient" of size "number_variables".
   // - returns 0 if the evaluations succeeded, a positive integer if they failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_objective_gradient_callback)(uno_int number_variables, const double* x, double* gradient,
      uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", the evaluation context "context" and an object
   // "user_data", and stores the entries of the sparse constraint Jacobian (with "number_constraints" rows) in the vector "jacobian_values" of size
   // "number_jacobian_nonzeros". The values should be in the same order as the Jacobian indices passed to
   // uno_set_constraints.
   // - returns 0 if the evaluation succeeded, a positive integer if it failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_constraints_jacobian_callback)(uno_int number_variables, uno_int number_constraints,
      uno_int number_jacobian_nonzeros, const double* x, double* jacobian_values, uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", an objective multiplier, a vector "multipliers" of
   // Lagrange multipliers of size "number_constraints", the evaluation context "context" and an object "user_data", and
   // stores the entries of the sparse Lagrangian Hessian in the vector "hessian_values" of size "number_hessian_nonzeros". The values should be
   // in the same order as the Hessian indices passed to uno_set_lagrangian_hessian.
   // Only one triangular part of the symmetric Lagrangian Hessian is provided: the entries are those passed to
   // uno_set_lagrangian_hessian, in the triangle declared there (UNO_LOWER_TRIANGLE or UNO_UPPER_TRIANGLE).
   // - returns 0 if the evaluation succeeded, a positive integer if it failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_lagrangian_hessian_callback)(uno_int number_variables, uno_int number_constraints,
      uno_int number_hessian_nonzeros, const double* x, double objective_multiplier, const double* multipliers,
      double* hessian_values, uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", a vector "vector" of size "number_variables", the
   // evaluation context "context" and an object "user_data", and stores the product of the Jacobian at "x" with "vector" in the vector "result" of size
   // "number_constraints".
   // - returns 0 if the evaluation succeeded, a positive integer if it failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_constraints_jacobian_operator_callback)(uno_int number_variables, uno_int number_constraints, const double* x,
      const double* vector, double* result, uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", a vector "vector" of size "number_constraints", the
   // evaluation context "context" and an object "user_data", and stores the product of the transposed Jacobian at "x" with "vector" in the vector "result"
   // of size "number_variables".
   // - returns 0 if the evaluation succeeded, a positive integer if it failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_constraints_jacobian_transposed_operator_callback)(uno_int number_variables, uno_int number_constraints,
      const double* x, const double* vector, double* result, uno_evaluation_context* context, void* user_data);

   // - takes as inputs a vector "x" of size "number_variables", an objective multiplier, a vector "multipliers" of
   // Lagrange multipliers of size "number_constraints", a vector "vector" of size "number_variables", the evaluation
   // context "context" and an object "user_data", and stores the product of the Lagrangian Hessian at "x" with "vector" in the vector "result" of size
   // "number_variables".
   // - returns 0 if the evaluation succeeded, a positive integer if it failed (Uno may then try another point), or a
   // negative integer to stop the optimization (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_lagrangian_hessian_operator_callback)(uno_int number_variables, uno_int number_constraints, const double* x,
      double objective_multiplier, const double* multipliers, const double* vector, double* result, uno_evaluation_context* context,
      void* user_data);

   // - takes as inputs the workspace of an evaluation context (not NULL) and an object "user_data", and destroys the
   // workspace.
   typedef void (*uno_evaluation_workspace_destructor)(void* workspace, void* user_data);

   // The two solver callbacks receive a handle "iterate" and the object "user_data" (the same for both callbacks).
   // The iterate is in the space of the model ("number_variables" and "number_constraints" of the model, no slack or
   // elastic variables), and the multipliers follow the Lagrangian sign convention of the model, as in the result. It is
   // queried with the uno_iterate_get_* functions, and is valid only during the call.

   // - called at each acceptable iterate (an iterate accepted by the globalization mechanism, also in the feasibility
   // restoration phase and at the final iterate).
   typedef void (*uno_notify_acceptable_iterate_callback)(const uno_iterate* iterate, void* user_data);

   // - called once per iteration, after the iterate was accepted, unless the optimization already stops (convergence,
   // small step, iteration limit or time limit).
   // - returns 0 to continue the optimization, and a nonzero value to stop it (UNO_OPTIMIZATION_USER_TERMINATION).
   typedef uno_int (*uno_termination_callback)(const uno_iterate* iterate, void* user_data);

   // - takes as inputs a vector "buffer" of size "length" (not null-terminated) and an object "user_data".
   // - returns the number of characters written ("length" upon success).
   typedef uno_int (*uno_logger_stream_callback)(const char* buffer, uno_int length, void* user_data);

   // get the current Uno version as v major.minor.patch
   UNO_API void uno_get_version(uno_int* major, uno_int* minor, uno_int* patch) UNO_NOEXCEPT;

   // returns a description of a status code (e.g. "the option does not exist" for UNO_STATUS_NOT_FOUND), or "unknown
   // status" if "status" is not a status code. The string is static: it remains valid for the lifetime of the program.
   UNO_API const char* uno_status_message(uno_int status) UNO_NOEXCEPT;

   // creates an optimization model that can be solved by Uno.
   // initially, the model contains "number_variables" variables, no objective function, and no constraints.
   // takes as inputs the type of problem (UNO_PROBLEM_LINEAR, UNO_PROBLEM_QUADRATIC, or UNO_PROBLEM_NONLINEAR), the
   // number of variables, two arrays of lower and upper bounds of size "number_variables" (NULL means -inf for the lower
   // bounds, +inf for the upper bounds), and the vector indexing (0 for C-style indexing, 1 for Fortran-style indexing).
   // bounds (of variables and constraints) whose magnitude is at least UNO_INFINITY (1e20) are infinite.
   // the new model is written into "model", and must be destroyed with uno_destroy_model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null "model", or a
   // non-positive number of variables), UNO_STATUS_INVALID_VALUE (problem type or base indexing) or UNO_STATUS_ERROR.
   // If it failed, *model is set to NULL (if "model" is not null).
   UNO_API uno_int uno_create_model(uno_int problem_type, uno_int number_variables, const double* variables_lower_bounds,
      const double* variables_upper_bounds, uno_int base_indexing, uno_model** model) UNO_NOEXCEPT;

   // creates an unconstrained optimization model that can be solved by Uno.
   // initially, the model contains "number_variables" variables, no bounds, no objective function, and no constraints.
   // takes as inputs the type of problem (UNO_PROBLEM_LINEAR, UNO_PROBLEM_QUADRATIC, or UNO_PROBLEM_NONLINEAR), the
   // number of variables, and the vector indexing (0 for C-style indexing, 1 for Fortran-style indexing).
   // the new model is written into "model", and the status codes are those of uno_create_model.
   UNO_API uno_int uno_create_unconstrained_model(uno_int problem_type, uno_int number_variables, uno_int base_indexing,
      uno_model** model) UNO_NOEXCEPT;

   // [optional]
   // sets the name of a given model (used e.g. in logs and KKT system dumps).
   // an empty name falls back to the interface default.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT,
   // UNO_STATUS_INVALID_VALUE or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_model_name(uno_model* model, const char* name) UNO_NOEXCEPT;

   // [optional]
   // sets the variables lower bounds of a given model.
   // takes as inputs an array of lower bounds of size "number_variables", different from NULL.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_variables_lower_bounds(uno_model* model, const double* variables_lower_bounds) UNO_NOEXCEPT;

   // [optional]
   // sets the variables upper bounds of a given model.
   // takes as inputs an array of upper bounds of size "number_variables", different from NULL.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_variables_upper_bounds(uno_model* model, const double* variables_upper_bounds) UNO_NOEXCEPT;

   // [optional]
   // sets the lower bound of a given variable.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_variable_lower_bound(uno_model* model, uno_int variable_index, double lower_bound) UNO_NOEXCEPT;

   // [optional]
   // sets the upper bound of a given variable.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_variable_upper_bound(uno_model* model, uno_int variable_index, double upper_bound) UNO_NOEXCEPT;

   // [optional]
   // sets the objective and objective gradient of a given model.
   // takes as inputs the optimization sense (UNO_MINIMIZE or UNO_MAXIMIZE), a function pointer of the objective
   // function and a function pointer of its gradient function.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT,
   // UNO_STATUS_INVALID_VALUE or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_objective(uno_model* model, uno_int optimization_sense, uno_objective_callback objective_function,
      uno_objective_gradient_callback objective_gradient) UNO_NOEXCEPT;

   // [optional]
   // sets the constraints and constraint Jacobian of a given model.
   // takes as inputs the number of constraints, a function pointer of the constraint functions, two arrays of lower and
   // upper bounds of size "number_constraints" (NULL means -inf for the lower bounds, +inf for the upper bounds), the
   // number of nonzero elements of the Jacobian, two arrays of row and column indices for the constraint Jacobian in
   // COOrdinate format, and a function pointer of the constraint Jacobian.
   // An entry may appear several times: the values of its duplicates are summed. The Jacobian callback still fills one
   // value per declared entry ("number_jacobian_nonzeros" values).
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT,
   // UNO_STATUS_INVALID_INDEX (a Jacobian entry outside the matrix) or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_constraints(uno_model* model, uno_int number_constraints, uno_constraints_callback constraint_functions,
      const double* constraints_lower_bounds, const double* constraints_upper_bounds, uno_int number_jacobian_nonzeros,
      const uno_int* jacobian_row_indices, const uno_int* jacobian_column_indices, uno_constraints_jacobian_callback jacobian) UNO_NOEXCEPT;

   // [optional]
   // sets the constraints lower bounds of a given model.
   // takes as inputs an array of lower bounds of size "number_constraints", different from NULL.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_constraints_lower_bounds(uno_model* model, const double* constraints_lower_bounds) UNO_NOEXCEPT;

   // [optional]
   // sets the constraints upper bounds of a given model.
   // takes as inputs an array of upper bounds of size "number_constraints", different from NULL.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_constraints_upper_bounds(uno_model* model, const double* constraints_upper_bounds) UNO_NOEXCEPT;

   // [optional]
   // sets the lower bound of a given constraint.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_constraint_lower_bound(uno_model* model, uno_int constraint_index, double lower_bound) UNO_NOEXCEPT;

   // [optional]
   // sets the upper bound of a given constraint.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_constraint_upper_bound(uno_model* model, uno_int constraint_index, double upper_bound) UNO_NOEXCEPT;

   // [optional]
   // sets the Jacobian operator (computes Jacobian-vector products) of a given model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_jacobian_operator(uno_model* model, uno_constraints_jacobian_operator_callback jacobian_operator) UNO_NOEXCEPT;

   // [optional]
   // sets the Jacobian transposed operator (computes Jacobian^T-vector products) of a given model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_jacobian_transposed_operator(uno_model* model, uno_constraints_jacobian_transposed_operator_callback jacobian_transposed_operator) UNO_NOEXCEPT;

   // [optional]
   // sets the Lagrangian Hessian of a given model.
   // /!\ since the Lagrangian Hessian is symmetric, we ask for either the lower or the upper triangular part of the
   // matrix.
   // takes as inputs the number of nonzero elements of the Lagrangian Hessian, UNO_LOWER_TRIANGLE ('L') or
   // UNO_UPPER_TRIANGLE ('U') depending on which triangular part is provided, two arrays of row and column indices for
   // the Hessian in COOrdinate format, and a function pointer of the Hessian.
   // An entry given in the other triangular part is mirrored (the matrix is symmetric): do not pass both triangles, the
   // duplicate entries would be summed. Each call replaces the whole Hessian and does not change the problem type of the
   // model. A Hessian without nonzeros is the zero matrix if a callback is given; with a NULL callback, the model has no
   // Hessian (Uno then picks a quasi-Newton approximation).
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT,
   // UNO_STATUS_INVALID_INDEX (an entry outside the matrix), UNO_STATUS_INVALID_VALUE or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_lagrangian_hessian(uno_model* model, uno_int number_hessian_nonzeros, uno_int hessian_triangular_part,
      const uno_int* hessian_row_indices, const uno_int* hessian_column_indices, uno_lagrangian_hessian_callback lagrangian_hessian) UNO_NOEXCEPT;

   // [optional]
   // sets the Lagrangian Hessian operator (computes Hessian-vector products) of a given model.
   // takes as inputs a function pointer of the Hessian operator.
   // The operator may be given without a Hessian callback (matrix-free): the model is then complete even if a positive
   // number of Hessian nonzeros was declared with a NULL callback. The Jacobian has no such alternative: its operators
   // complement the Jacobian callback, they do not replace it.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_lagrangian_hessian_operator(uno_model* model, uno_lagrangian_hessian_operator_callback lagrangian_hessian_operator) UNO_NOEXCEPT;

   // [optional]
   // sets the sign convention of the Lagrangian of a given model:
   // if "lagrangian_sign_convention" == UNO_MULTIPLIER_POSITIVE, the Lagrangian is rho*f(x) + y^T c(x)
   // if "lagrangian_sign_convention" == UNO_MULTIPLIER_NEGATIVE, the Lagrangian is rho*f(x) - y^T c(x)
   // if not set, Uno defaults to UNO_MULTIPLIER_NEGATIVE.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT,
   // UNO_STATUS_INVALID_VALUE or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_lagrangian_sign_convention(uno_model* model, uno_int lagrangian_sign_convention) UNO_NOEXCEPT;

   // [optional]
   // sets the user data of a given model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_user_data(uno_model* model, void* user_data) UNO_NOEXCEPT;

   // [optional]
   // sets the destructor of the workspaces attached to the evaluation contexts of a given model (see "Evaluation
   // contexts"). When Uno destroys a context, it calls the destructor with the workspace of the context (if not NULL)
   // and the user data. If not set, the workspaces are not destroyed by Uno.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_evaluation_workspace_destructor(uno_model* model, uno_evaluation_workspace_destructor workspace_destructor) UNO_NOEXCEPT;

   // [optional]
   // sets one component of the initial primal iterate for a given model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_initial_primal_iterate_component(uno_model* model, uno_int index, double initial_primal_component) UNO_NOEXCEPT;

   // [optional]
   // sets one component of the initial dual iterate for a given model. The initial multipliers follow the same
   // conventions (optimization sense and Lagrangian sign convention) as the multipliers of the result: a multiplier of a
   // result can be passed back as an initial multiplier.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_INDEX
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_initial_dual_iterate_component(uno_model* model, uno_int index, double initial_dual_component) UNO_NOEXCEPT;

   // [optional]
   // sets the initial primal iterate of a given model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_initial_primal_iterate(uno_model* model, const double* initial_primal_iterate) UNO_NOEXCEPT;

   // [optional]
   // sets the initial dual iterate of a given model.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_initial_dual_iterate(uno_model* model, const double* initial_dual_iterate) UNO_NOEXCEPT;

   // gets the number of variables of a given model: the size of the primal and bound dual vectors of the iterates and of
   // the result.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT. The value is written only if
   // it succeeded.
   UNO_API uno_int uno_get_model_number_variables(const uno_model* model, uno_int* number_variables) UNO_NOEXCEPT;

   // gets the number of constraints of a given model (0 if uno_set_constraints was not called): the size of the
   // constraint dual vectors of the iterates and of the result, and of the constraint values of the result.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT. The value is written only if
   // it succeeded.
   UNO_API uno_int uno_get_model_number_constraints(const uno_model* model, uno_int* number_constraints) UNO_NOEXCEPT;

   // creates the Uno solver.
   // the new solver is written into "solver", and must be destroyed with uno_destroy_solver.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null "solver") or
   // UNO_STATUS_ERROR (e.g. out of memory). If it failed, *solver is set to NULL (if "solver" is not null).
   UNO_API uno_int uno_create_solver(uno_solver** solver) UNO_NOEXCEPT;

   // sets a particular option in the Uno solver.
   // takes as inputs the name of the option and the value to which it should be set.
   // the possible types are integer, double, bool and string. The value of a string option with enumerated values
   // (e.g. logger, hessian_model, linear_solver) is checked against the possible values. A string value longer than
   // UNO_MAX_STRING_LENGTH is invalid (UNO_STATUS_INVALID_VALUE), and so is an option name (UNO_STATUS_NOT_FOUND).
   // returns UNO_STATUS_SUCCESS if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_NOT_FOUND,
   // UNO_STATUS_WRONG_TYPE, UNO_STATUS_INVALID_VALUE or UNO_STATUS_ERROR. If it failed, the options are unchanged.
   UNO_API uno_int uno_set_solver_integer_option(uno_solver* solver, const char* option_name, uno_int option_value) UNO_NOEXCEPT;
   UNO_API uno_int uno_set_solver_double_option(uno_solver* solver, const char* option_name, double option_value) UNO_NOEXCEPT;
   UNO_API uno_int uno_set_solver_bool_option(uno_solver* solver, const char* option_name, bool option_value) UNO_NOEXCEPT;
   UNO_API uno_int uno_set_solver_string_option(uno_solver* solver, const char* option_name, const char* option_value) UNO_NOEXCEPT;

   // gets the type of an option (the option types do not depend on the solver).
   // takes as inputs the name of the option and a pointer to the type, into which UNO_OPTION_TYPE_INTEGER,
   // UNO_OPTION_TYPE_DOUBLE, UNO_OPTION_TYPE_BOOL or UNO_OPTION_TYPE_STRING is written.
   // returns UNO_STATUS_SUCCESS if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null option name or pointer),
   // UNO_STATUS_NOT_FOUND (no option has this name, e.g. a name longer than UNO_MAX_STRING_LENGTH) or
   // UNO_STATUS_ERROR. The type is written only if it succeeded. No message is printed: this function can be used to
   // check whether an option exists.
   UNO_API uno_int uno_get_option_type(const char* option_name, uno_int* option_type) UNO_NOEXCEPT;

   // gets the number of Uno options.
   UNO_API uno_int uno_get_number_options(void) UNO_NOEXCEPT;

   // gets the name and the type of the option with a given index, between 0 and uno_get_number_options() - 1 (0-based,
   // whatever the base indexing of the models). The options are sorted by name. The name (at most
   // UNO_MAX_STRING_LENGTH characters) is owned by Uno and remains valid until the end of the program.
   // takes as outputs a pointer to the name and a pointer to the type (UNO_OPTION_TYPE_INTEGER, UNO_OPTION_TYPE_DOUBLE,
   // UNO_OPTION_TYPE_BOOL or UNO_OPTION_TYPE_STRING).
   // returns UNO_STATUS_SUCCESS if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null output),
   // UNO_STATUS_INVALID_INDEX or UNO_STATUS_ERROR. The outputs are written only if it succeeded.
   UNO_API uno_int uno_get_option(uno_int index, const char** option_name, uno_int* option_type) UNO_NOEXCEPT;

   // [optional] loads the options from a given option file.
   // takes as input the name of the option file. A name longer than UNO_MAX_STRING_LENGTH is invalid
   // (UNO_STATUS_INVALID_FILE).
   // returns UNO_STATUS_SUCCESS if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_FILE,
   // UNO_STATUS_NOT_FOUND, UNO_STATUS_INVALID_VALUE or UNO_STATUS_ERROR. If it failed, the options are unchanged.
   UNO_API uno_int uno_load_solver_option_file(uno_solver* solver, const char* file_name) UNO_NOEXCEPT;

   // sets a particular preset in the Uno solver. A preset name longer than UNO_MAX_STRING_LENGTH is invalid
   // (UNO_STATUS_INVALID_VALUE).
   // returns UNO_STATUS_SUCCESS if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_VALUE
   // or UNO_STATUS_ERROR. If it failed, the options are unchanged.
   UNO_API uno_int uno_set_solver_preset(uno_solver* solver, const char* preset_name) UNO_NOEXCEPT;

   // [optional]
   // sets the user callbacks for solver (a null callback is not called). "user_data" is passed to both callbacks.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_BUSY (called
   // during uno_optimize with this solver, e.g. from a callback) or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_solver_callbacks(uno_solver* solver, uno_notify_acceptable_iterate_callback notify_acceptable_iterate_callback,
      uno_termination_callback termination_callback, void* user_data) UNO_NOEXCEPT;

   // the following functions query the iterate passed to the solver callbacks (only during the call).
   // they write the value into their last argument and return UNO_STATUS_SUCCESS if it succeeded, otherwise
   // UNO_STATUS_INVALID_ARGUMENT (null iterate or pointer, or invalid size). The value is written only if it succeeded.
   // The vector getters copy a vector into an array of size "size", which must equal the corresponding dimension of the
   // optimized model (see uno_get_model_number_variables and uno_get_model_number_constraints). An array of size 0 may be
   // NULL.

   // gets the primal iterate (array of size "number_variables")
   UNO_API uno_int uno_iterate_get_primals(const uno_iterate* iterate, uno_int size, double* primals) UNO_NOEXCEPT;

   // gets the multipliers of the constraints (array of size "number_constraints"), of the lower bounds and of the upper
   // bounds (arrays of size "number_variables")
   UNO_API uno_int uno_iterate_get_constraint_multipliers(const uno_iterate* iterate, uno_int size, double* constraint_multipliers) UNO_NOEXCEPT;
   UNO_API uno_int uno_iterate_get_lower_bound_multipliers(const uno_iterate* iterate, uno_int size, double* lower_bound_multipliers) UNO_NOEXCEPT;
   UNO_API uno_int uno_iterate_get_upper_bound_multipliers(const uno_iterate* iterate, uno_int size, double* upper_bound_multipliers) UNO_NOEXCEPT;

   // gets the objective multiplier
   UNO_API uno_int uno_iterate_get_objective_multiplier(const uno_iterate* iterate, double* objective_multiplier) UNO_NOEXCEPT;

   // gets the primal feasibility, stationarity and complementarity residuals of the iterate
   UNO_API uno_int uno_iterate_get_primal_feasibility(const uno_iterate* iterate, double* primal_feasibility) UNO_NOEXCEPT;
   UNO_API uno_int uno_iterate_get_stationarity(const uno_iterate* iterate, double* stationarity) UNO_NOEXCEPT;
   UNO_API uno_int uno_iterate_get_complementarity(const uno_iterate* iterate, double* complementarity) UNO_NOEXCEPT;

   // The evaluation callbacks can query and modify the evaluation context they receive (see "Evaluation contexts")
   // with the following functions.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT.

   // gets the workspace attached to the evaluation context (NULL if none)
   UNO_API uno_int uno_evaluation_context_get_workspace(const uno_evaluation_context* context, void** workspace) UNO_NOEXCEPT;

   // attaches a workspace to the evaluation context. A workspace previously attached is replaced, but not destroyed
   UNO_API uno_int uno_evaluation_context_set_workspace(uno_evaluation_context* context, void* workspace) UNO_NOEXCEPT;

   // [optional]
   // sets the default logger stream callback, shared by all the solvers that have no logger stream of their own
   // (see uno_set_solver_logger_stream_callback). The default logger stream is not synchronized: solvers that run
   // concurrently on different threads must have their own logger streams.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null callback)
   // or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_logger_stream_callback(uno_logger_stream_callback logger_stream_callback, void* user_data) UNO_NOEXCEPT;

   // [optional]
   // resets the default logger stream to the standard output.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_ERROR.
   UNO_API uno_int uno_reset_logger_stream(void) UNO_NOEXCEPT;

   // [optional]
   // sets the logger stream callback of the solver: the output of the functions that take this solver as argument
   // (uno_optimize, the options and the result functions) goes to this callback instead of the default logger stream
   // (uno_set_logger_stream_callback). Each solver has its own logger: the output of solvers that have their own logger
   // streams and are used concurrently from different threads does not get mixed up. The other functions (e.g. the
   // model functions) write to the stream of the solver whose function runs on the current thread (e.g. from a callback
   // during uno_optimize), otherwise to the default logger stream. A solver without a logger stream of its own writes
   // to the default logger stream, also when it is used within a function of another solver (e.g. from a callback).
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null solver or callback),
   // UNO_STATUS_BUSY (called during uno_optimize with this solver, e.g. from a callback: the stream in use would be
   // destroyed) or UNO_STATUS_ERROR.
   UNO_API uno_int uno_set_solver_logger_stream_callback(uno_solver* solver, uno_logger_stream_callback logger_stream_callback,
      void* user_data) UNO_NOEXCEPT;

   // [optional]
   // resets the logger stream of the solver: its output goes to the default logger stream.
   // returns UNO_STATUS_SUCCESS (0) if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT (null solver), UNO_STATUS_BUSY
   // (called during uno_optimize with this solver, e.g. from a callback) or UNO_STATUS_ERROR.
   UNO_API uno_int uno_reset_solver_logger_stream(uno_solver* solver) UNO_NOEXCEPT;

   // optimizes a given model using the Uno solver and given options. The logger level (option "logger") and the logger
   // stream of the solver apply during the optimization only: the previous ones are restored afterwards.
   // returns UNO_STATUS_SUCCESS if the optimization was carried out (its outcome is given by
   // uno_get_optimization_status), otherwise UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_INVALID_MODEL,
   // UNO_STATUS_INVALID_OPTIONS, UNO_STATUS_BUSY (called during uno_optimize with this solver, e.g. from a callback) or
   // UNO_STATUS_ERROR. An error raised during the optimization itself (including the
   // construction of the subproblem solvers, e.g. an unavailable linear solver) is reported by the optimization status
   // UNO_OPTIMIZATION_ALGORITHMIC_ERROR. The result of a previous optimization is discarded in all cases.
   // The optimization works on a copy of the model taken when it starts: the model may be modified or destroyed during
   // the optimization (e.g. from a callback), which affects only the next optimizations.
   UNO_API uno_int uno_optimize(uno_solver* solver, uno_model* model) UNO_NOEXCEPT;

   // gets the description of the optimization method used by Uno to solve the model
   // example: TR Fletcher-filter restoration inequality-constrained SQP method with exact Hessian and no inertia correction
   // like the other result getters, returns UNO_STATUS_SUCCESS if it succeeded, otherwise UNO_STATUS_INVALID_ARGUMENT or
   // UNO_STATUS_NOT_AVAILABLE (no optimization yet, or uno_optimize failed). The string is owned by the solver:
   // it remains valid until the next uno_optimize or uno_destroy_solver. It has at most UNO_MAX_STRING_LENGTH
   // characters.
   UNO_API uno_int uno_get_method_description(const uno_solver* solver, const char** method_description) UNO_NOEXCEPT;

   // gets the value of a particular option in the Uno solver.
   // takes as inputs the name of the option and a pointer to the value.
   // the possible types are integer, double, bool and string.
   // the value is the one set by the user, otherwise by the preset, otherwise the default value. After a successful
   // uno_optimize, and until the options are modified, the value is the one used by the solve: this includes the values
   // picked by the "auto" preset and, for a string option, the value overridden by the solver (e.g. hessian_model). If
   // the options are modified during uno_optimize (e.g. from a callback), the value is the one set by the user,
   // otherwise by the preset, otherwise the default value.
   // returns UNO_STATUS_SUCCESS if it succeeded, UNO_STATUS_NOT_SET if the option has no value, otherwise
   // UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_NOT_FOUND, UNO_STATUS_WRONG_TYPE or UNO_STATUS_ERROR. The value is
   // written only if the status is UNO_STATUS_SUCCESS.
   // the string is owned by the solver: it remains valid until the options of the solver are modified, the next
   // uno_optimize, or uno_destroy_solver. It has at most UNO_MAX_STRING_LENGTH characters.
   UNO_API uno_int uno_get_solver_integer_option(const uno_solver* solver, const char* option_name, uno_int* option_value) UNO_NOEXCEPT;
   UNO_API uno_int uno_get_solver_double_option(const uno_solver* solver, const char* option_name, double* option_value) UNO_NOEXCEPT;
   UNO_API uno_int uno_get_solver_bool_option(const uno_solver* solver, const char* option_name, bool* option_value) UNO_NOEXCEPT;
   UNO_API uno_int uno_get_solver_string_option(const uno_solver* solver, const char* option_name, const char** option_value) UNO_NOEXCEPT;

   // the following functions get the result of the last optimization (once the model was solved).
   // they write the value into their last argument and return UNO_STATUS_SUCCESS if it succeeded, otherwise
   // UNO_STATUS_INVALID_ARGUMENT, UNO_STATUS_NOT_AVAILABLE (no optimization yet, or uno_optimize failed),
   // UNO_STATUS_INVALID_INDEX (for the components) or UNO_STATUS_ERROR. The value is written only if the status is
   // UNO_STATUS_SUCCESS. The indices of the components follow the base indexing of the model.

   // gets the optimization status (UNO_OPTIMIZATION_SUCCESS, UNO_OPTIMIZATION_ITERATION_LIMIT, ...)
   UNO_API uno_int uno_get_optimization_status(const uno_solver* solver, uno_int* optimization_status) UNO_NOEXCEPT;

   // gets the solution status (UNO_SOLUTION_FEASIBLE_KKT_POINT, ...)
   UNO_API uno_int uno_get_solution_status(const uno_solver* solver, uno_int* solution_status) UNO_NOEXCEPT;

   // gets the objective value at the solution
   UNO_API uno_int uno_get_solution_objective(const uno_solver* solver, double* solution_objective) UNO_NOEXCEPT;

   // gets one component of the primal solution
   UNO_API uno_int uno_get_primal_solution_component(const uno_solver* solver, uno_int index, double* primal_component) UNO_NOEXCEPT;

   // gets one component of the constraint dual solution
   UNO_API uno_int uno_get_constraint_dual_solution_component(const uno_solver* solver, uno_int index, double* constraint_dual_component) UNO_NOEXCEPT;

   // gets one component of the lower bound dual solution
   UNO_API uno_int uno_get_lower_bound_dual_solution_component(const uno_solver* solver, uno_int index, double* lower_bound_dual_component) UNO_NOEXCEPT;

   // gets one component of the upper bound dual solution
   UNO_API uno_int uno_get_upper_bound_dual_solution_component(const uno_solver* solver, uno_int index, double* upper_bound_dual_component) UNO_NOEXCEPT;

   // The following vector getters copy a vector of the result into an array of size "size". The size must equal the
   // corresponding dimension of the solved model (see uno_get_model_number_variables and
   // uno_get_model_number_constraints), otherwise UNO_STATUS_INVALID_ARGUMENT is returned and nothing is written: this
   // catches an array allocated for another model (e.g. when a solver is reused). An array of size 0 may be NULL.

   // gets the primal solution (array of size "number_variables")
   UNO_API uno_int uno_get_primal_solution(const uno_solver* solver, uno_int size, double* primal_solution) UNO_NOEXCEPT;

   // A multiplier that could not be computed is NaN (e.g. the bound multiplier of a variable fixed by the preprocessing,
   // recovered from the derivatives at the solution, when a derivative cannot be evaluated or after a termination
   // request): a solve that would otherwise succeed then returns UNO_OPTIMIZATION_EVALUATION_ERROR.

   // gets the dual solution associated with the constraints (array of size "number_constraints")
   UNO_API uno_int uno_get_constraint_dual_solution(const uno_solver* solver, uno_int size, double* constraint_dual_solution) UNO_NOEXCEPT;

   // gets the dual solution associated with the lower bounds (array of size "number_variables")
   UNO_API uno_int uno_get_lower_bound_dual_solution(const uno_solver* solver, uno_int size, double* lower_bound_dual_solution) UNO_NOEXCEPT;

   // gets the dual solution associated with the upper bounds (array of size "number_variables")
   UNO_API uno_int uno_get_upper_bound_dual_solution(const uno_solver* solver, uno_int size, double* upper_bound_dual_solution) UNO_NOEXCEPT;

   // gets the values of the constraints at the solution (array of size "number_constraints")
   UNO_API uno_int uno_get_solution_constraints(const uno_solver* solver, uno_int size, double* constraint_values) UNO_NOEXCEPT;

   // gets the primal feasibility residual at the solution
   UNO_API uno_int uno_get_solution_primal_feasibility(const uno_solver* solver, double* primal_feasibility) UNO_NOEXCEPT;

   // gets the stationarity residual at the solution
   UNO_API uno_int uno_get_solution_stationarity(const uno_solver* solver, double* stationarity) UNO_NOEXCEPT;

   // gets the complementarity residual at the solution
   UNO_API uno_int uno_get_solution_complementarity(const uno_solver* solver, double* complementarity) UNO_NOEXCEPT;

   // gets the number of outer iterations required by the solver
   UNO_API uno_int uno_get_number_iterations(const uno_solver* solver, uno_int* number_iterations) UNO_NOEXCEPT;

   // gets the time (wall-clock, in seconds) of the optimization
   UNO_API uno_int uno_get_solve_time(const uno_solver* solver, double* solve_time) UNO_NOEXCEPT;

   // gets the number of objective evaluations required by the solver
   UNO_API uno_int uno_get_number_objective_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT;

   // gets the number of constraint evaluations required by the solver
   UNO_API uno_int uno_get_number_constraint_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT;

   // gets the number of objective gradient evaluations required by the solver
   UNO_API uno_int uno_get_number_objective_gradient_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT;

   // gets the number of constraint Jacobian evaluations required by the solver
   UNO_API uno_int uno_get_number_jacobian_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT;

   // gets the number of Lagrangian Hessian evaluations required by the solver
   UNO_API uno_int uno_get_number_hessian_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT;

   // gets the number of subproblems solved by the solver
   UNO_API uno_int uno_get_number_subproblems_solved(const uno_solver* solver, uno_int* number_subproblems) UNO_NOEXCEPT;

   // destroys a given Uno model (nothing if "model" is NULL). Once destroyed, the model cannot be used anymore. A model
   // may be destroyed during its optimization (e.g. from a callback): the optimization works on a copy of the model.
   UNO_API void uno_destroy_model(uno_model* model) UNO_NOEXCEPT;

   // destroys a given Uno solver (nothing if "solver" is NULL). Once destroyed, the solver cannot be used anymore. If it
   // is destroyed during its optimization (e.g. from a callback), the optimization carries on, and the solver is
   // destroyed when uno_optimize returns (its result is then lost).
   UNO_API void uno_destroy_solver(uno_solver* solver) UNO_NOEXCEPT;

#ifdef __cplusplus
}
#endif

#endif // UNO_C_API_H
