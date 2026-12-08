// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Tests of the functions of the C API that deal with options, compiled as C: a C caller cannot catch C++ exceptions,
// so any exception that crossed the C interface would abort this program

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "uno/Uno_C_API.h"

static int number_failures = 0;

#define CHECK(condition) \
   do { \
      if (!(condition)) { \
         fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #condition); \
         ++number_failures; \
      } \
   } while (0)

// creates a solver (NULL upon failure)
static uno_solver* new_solver(void) {
   uno_solver* solver = NULL;
   CHECK(uno_create_solver(&solver) == UNO_SOLVER_SUCCESS);
   return solver;
}

static void test_setters(void) {
   uno_solver* solver = new_solver();
   CHECK(uno_set_solver_integer_option(solver, "max_iterations", 50) == UNO_OPTIONS_SUCCESS);
   CHECK(uno_set_solver_double_option(solver, "primal_tolerance", 1e-6) == UNO_OPTIONS_SUCCESS);
   CHECK(uno_set_solver_bool_option(solver, "print_solution", true) == UNO_OPTIONS_SUCCESS);
   CHECK(uno_set_solver_string_option(solver, "hessian_model", "LBFGS") == UNO_OPTIONS_SUCCESS);
   CHECK(uno_set_solver_preset(solver, "filtersqp") == UNO_OPTIONS_SUCCESS);

   // unknown option
   CHECK(uno_set_solver_integer_option(solver, "max_iteration", 50) == UNO_OPTIONS_NOT_FOUND);
   CHECK(uno_set_solver_string_option(solver, "loger", "INFO") == UNO_OPTIONS_NOT_FOUND);
   // wrong type
   CHECK(uno_set_solver_double_option(solver, "max_iterations", 50.) == UNO_OPTIONS_WRONG_TYPE);
   CHECK(uno_set_solver_bool_option(solver, "logger", true) == UNO_OPTIONS_WRONG_TYPE);
   // invalid value (#1070)
   CHECK(uno_set_solver_string_option(solver, "logger", "SOLENT") == UNO_OPTIONS_INVALID_VALUE);
   CHECK(uno_set_solver_preset(solver, "snopt") == UNO_OPTIONS_INVALID_VALUE);
   // null arguments
   CHECK(uno_set_solver_integer_option(NULL, "max_iterations", 50) == UNO_OPTIONS_INVALID_ARGUMENT);
   CHECK(uno_set_solver_integer_option(solver, NULL, 50) == UNO_OPTIONS_INVALID_ARGUMENT);
   CHECK(uno_set_solver_string_option(solver, "logger", NULL) == UNO_OPTIONS_INVALID_ARGUMENT);
   CHECK(uno_set_solver_preset(solver, NULL) == UNO_OPTIONS_INVALID_ARGUMENT);
   // option file
   CHECK(uno_load_solver_option_file(solver, "this_option_file_does_not_exist.opt") == UNO_OPTIONS_INVALID_FILE);
   CHECK(uno_load_solver_option_file(solver, NULL) == UNO_OPTIONS_INVALID_ARGUMENT);
   // option type
   uno_int type = -2;
   CHECK(uno_get_option_type("logger", &type) == UNO_OPTIONS_SUCCESS && type == UNO_OPTION_TYPE_STRING);
   CHECK(uno_get_option_type("loger", &type) == UNO_OPTIONS_NOT_FOUND);
   CHECK(uno_get_option_type(NULL, &type) == UNO_OPTIONS_INVALID_ARGUMENT);
   uno_destroy_solver(solver);
}

static void test_getters(void) {
   uno_solver* solver = new_solver();
   uno_int integer_value = -1;
   double double_value = -1.;
   bool bool_value = false;
   const char* string_value = NULL;

   CHECK(uno_set_solver_integer_option(solver, "max_iterations", 50) == UNO_OPTIONS_SUCCESS);
   CHECK(uno_get_solver_integer_option(solver, "max_iterations", &integer_value) == UNO_OPTIONS_SUCCESS);
   CHECK(integer_value == 50);
   CHECK(uno_get_solver_double_option(solver, "primal_tolerance", &double_value) == UNO_OPTIONS_SUCCESS);
   CHECK(double_value > 0.);
   CHECK(uno_get_solver_bool_option(solver, "print_solution", &bool_value) == UNO_OPTIONS_SUCCESS);
   CHECK(uno_get_solver_string_option(solver, "logger", &string_value) == UNO_OPTIONS_SUCCESS);
   CHECK(string_value != NULL && strcmp(string_value, "INFO") == 0);

   // unknown option, wrong type, null arguments: the value is untouched
   integer_value = -1;
   CHECK(uno_get_solver_integer_option(solver, "max_iteration", &integer_value) == UNO_OPTIONS_NOT_FOUND);
   CHECK(uno_get_solver_integer_option(solver, "primal_tolerance", &integer_value) == UNO_OPTIONS_WRONG_TYPE);
   CHECK(uno_get_solver_integer_option(NULL, "max_iterations", &integer_value) == UNO_OPTIONS_INVALID_ARGUMENT);
   CHECK(uno_get_solver_integer_option(solver, NULL, &integer_value) == UNO_OPTIONS_INVALID_ARGUMENT);
   CHECK(uno_get_solver_integer_option(solver, "max_iterations", NULL) == UNO_OPTIONS_INVALID_ARGUMENT);
   CHECK(integer_value == -1);

   // #925: the options set by the "auto" preset have no value before the solve
   string_value = NULL;
   CHECK(uno_get_solver_string_option(solver, "globalization_mechanism", &string_value) == UNO_OPTIONS_NOT_SET);
   CHECK(uno_get_solver_string_option(solver, "option_file", &string_value) == UNO_OPTIONS_NOT_SET);
   CHECK(string_value == NULL);
   CHECK(uno_set_solver_preset(solver, "ipopt") == UNO_OPTIONS_SUCCESS);
   CHECK(uno_get_solver_string_option(solver, "globalization_mechanism", &string_value) == UNO_OPTIONS_SUCCESS);
   CHECK(string_value != NULL && strcmp(string_value, "LS") == 0);
   uno_destroy_solver(solver);
}

// #925: getting the value of every option never fails, before and after setting a preset
static void test_list_options(const char* preset) {
   uno_solver* solver = new_solver();
   if (preset != NULL) {
      CHECK(uno_set_solver_preset(solver, preset) == UNO_OPTIONS_SUCCESS);
   }
   size_t number_options = 0;
   const uno_int total_number_options = uno_get_number_options();
   for (uno_int index = 0; index < total_number_options; ++index) {
      const char* name = NULL;
      uno_int type = UNO_OPTION_TYPE_NOT_FOUND;
      if (uno_get_option(index, &name, &type) != UNO_OPTIONS_SUCCESS) {
         fprintf(stderr, "option %d: uno_get_option failed\n", (int)index);
         ++number_failures;
         continue;
      }
      uno_int status = UNO_OPTIONS_ERROR;
      if (type == UNO_OPTION_TYPE_INTEGER) {
         uno_int value;
         status = uno_get_solver_integer_option(solver, name, &value);
      }
      else if (type == UNO_OPTION_TYPE_DOUBLE) {
         double value;
         status = uno_get_solver_double_option(solver, name, &value);
      }
      else if (type == UNO_OPTION_TYPE_BOOL) {
         bool value;
         status = uno_get_solver_bool_option(solver, name, &value);
      }
      else if (type == UNO_OPTION_TYPE_STRING) {
         const char* value;
         status = uno_get_solver_string_option(solver, name, &value);
      }
      if (status != UNO_OPTIONS_SUCCESS && status != UNO_OPTIONS_NOT_SET) {
         fprintf(stderr, "option %s: status %d\n", name, (int)status);
         ++number_failures;
      }
      ++number_options;
   }
   CHECK(number_options > 0);
   uno_destroy_solver(solver);
}

static void test_optimize_with_invalid_arguments(void) {
   uno_solver* solver = new_solver();
   uno_model* model = NULL;
   CHECK(uno_create_unconstrained_model(UNO_PROBLEM_NONLINEAR, 2, UNO_ZERO_BASED_INDEXING, &model) == UNO_MODEL_SUCCESS);
   CHECK(uno_optimize(NULL, model) == UNO_OPTIMIZE_INVALID_ARGUMENT);
   CHECK(uno_optimize(solver, NULL) == UNO_OPTIMIZE_INVALID_ARGUMENT);
   // neither objective nor constraints
   CHECK(uno_optimize(solver, model) == UNO_OPTIMIZE_INVALID_MODEL);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

int main(void) {
   test_setters();
   test_getters();
   test_list_options(NULL);
   test_list_options("filtersqp");
   test_list_options("ipopt");
   test_optimize_with_invalid_arguments();
   if (number_failures > 0) {
      fprintf(stderr, "%d check(s) failed\n", number_failures);
      return EXIT_FAILURE;
   }
   printf("All option tests passed.\n");
   return EXIT_SUCCESS;
}
