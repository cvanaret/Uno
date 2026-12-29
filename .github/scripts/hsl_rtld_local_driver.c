// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Loads libuno with RTLD_LOCAL, as Python (ctypes) and Julia do, and solves HS015 (Hock-Schittkowski problem 15, the
// problem of hs015.nl, written here with the C API: no AMPL model is read) with the ipopt preset and the default
// linear solver (logger INFO: the log names the linear solver). Checks the lookup of the libHSL extensions in the library
// that libuno links (test_hsl_hotswap.sh): uno_ampl, an executable, takes another path.
// usage: hsl_rtld_local_driver <libuno.so>
// build: cc -I<Uno>/interfaces/C -o hsl_rtld_local_driver hsl_rtld_local_driver.c -ldl -lm (libuno is not linked)

#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include "Uno_C_API.h"

// the functions of the C API, resolved in libuno (never called directly: libuno is not linked)
#define UNO_FUNCTIONS(X) X(uno_create_model) X(uno_set_objective) X(uno_set_constraints) X(uno_set_lagrangian_hessian) \
   X(uno_set_lagrangian_sign_convention) X(uno_set_initial_primal_iterate) X(uno_create_solver) \
   X(uno_set_solver_preset) X(uno_set_solver_string_option) X(uno_optimize) X(uno_get_optimization_status) \
   X(uno_get_solution_objective) X(uno_destroy_solver) X(uno_destroy_model)
#define UNO_DECLARE_POINTER(function) static __typeof__(&function) p_##function;
UNO_FUNCTIONS(UNO_DECLARE_POINTER)

static uno_int objective(uno_int n, const double* x, double* value, uno_evaluation_context* context, void* data) {
   (void)n; (void)context; (void)data;
   *value = 100.*pow(x[1] - x[0]*x[0], 2.) + pow(1. - x[0], 2.);
   return 0;
}

static uno_int gradient(uno_int n, const double* x, double* g, uno_evaluation_context* context, void* data) {
   (void)n; (void)context; (void)data;
   g[0] = 400.*pow(x[0], 3.) - 400.*x[0]*x[1] + 2.*x[0] - 2.;
   g[1] = 200.*(x[1] - x[0]*x[0]);
   return 0;
}

static uno_int constraints(uno_int n, uno_int m, const double* x, double* c, uno_evaluation_context* context,
      void* data) {
   (void)n; (void)m; (void)context; (void)data;
   c[0] = x[0]*x[1];
   c[1] = x[0] + x[1]*x[1];
   return 0;
}

static uno_int jacobian(uno_int n, uno_int m, uno_int nnz, const double* x, double* values,
      uno_evaluation_context* context, void* data) {
   (void)n; (void)m; (void)nnz; (void)context; (void)data;
   values[0] = x[1];
   values[1] = 1.;
   values[2] = x[0];
   values[3] = 2.*x[1];
   return 0;
}

static uno_int hessian(uno_int n, uno_int m, uno_int nnz, const double* x, double sigma, const double* y,
      double* values, uno_evaluation_context* context, void* data) {
   (void)n; (void)m; (void)nnz; (void)context; (void)data;
   values[0] = sigma*(1200.*x[0]*x[0] - 400.*x[1] + 2.);
   values[1] = -400.*sigma*x[0] - y[0];
   values[2] = 200.*sigma - 2.*y[1];
   return 0;
}

int main(int argc, char** argv) {
   if (argc != 2) {
      fprintf(stderr, "usage: %s <libuno.so>\n", argv[0]);
      return 2;
   }
   void* libuno = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
   if (libuno == NULL) {
      fprintf(stderr, "dlopen failed: %s\n", dlerror());
      return 1;
   }
#define UNO_RESOLVE_POINTER(function) \
   *(void**)(&p_##function) = dlsym(libuno, #function); \
   if (p_##function == NULL) { fprintf(stderr, "%s not found in %s\n", #function, argv[1]); return 1; }
   UNO_FUNCTIONS(UNO_RESOLVE_POINTER)

   double variables_lower_bounds[] = {-INFINITY, -INFINITY};
   double variables_upper_bounds[] = {0.5, INFINITY};
   double constraints_lower_bounds[] = {1., 0.};
   double constraints_upper_bounds[] = {INFINITY, INFINITY};
   uno_int jacobian_rows[] = {0, 1, 0, 1};
   uno_int jacobian_columns[] = {0, 0, 1, 1};
   uno_int hessian_rows[] = {0, 1, 1};
   uno_int hessian_columns[] = {0, 0, 1};
   double x0[] = {-2., 1.};

   uno_model* model = NULL;
   uno_solver* solver = NULL;
   if (p_uno_create_model(UNO_PROBLEM_NONLINEAR, 2, variables_lower_bounds, variables_upper_bounds,
         UNO_ZERO_BASED_INDEXING, &model) != UNO_STATUS_SUCCESS ||
       p_uno_set_objective(model, UNO_MINIMIZE, objective, gradient) != UNO_STATUS_SUCCESS ||
       p_uno_set_constraints(model, 2, constraints, constraints_lower_bounds, constraints_upper_bounds, 4,
         jacobian_rows, jacobian_columns, jacobian) != UNO_STATUS_SUCCESS ||
       p_uno_set_lagrangian_hessian(model, 3, UNO_LOWER_TRIANGLE, hessian_rows, hessian_columns, hessian) !=
         UNO_STATUS_SUCCESS ||
       p_uno_set_lagrangian_sign_convention(model, UNO_MULTIPLIER_NEGATIVE) != UNO_STATUS_SUCCESS ||
       p_uno_set_initial_primal_iterate(model, x0) != UNO_STATUS_SUCCESS ||
       p_uno_create_solver(&solver) != UNO_STATUS_SUCCESS ||
       p_uno_set_solver_preset(solver, "ipopt") != UNO_STATUS_SUCCESS ||
       p_uno_set_solver_string_option(solver, "logger", "INFO") != UNO_STATUS_SUCCESS) {
      fprintf(stderr, "the model or the solver could not be set up\n");
      return 1;
   }
   uno_int optimization_status = -1;
   double objective_value = NAN;
   const int solved = p_uno_optimize(solver, model) == UNO_STATUS_SUCCESS &&
      p_uno_get_optimization_status(solver, &optimization_status) == UNO_STATUS_SUCCESS &&
      optimization_status == UNO_OPTIMIZATION_SUCCESS &&
      p_uno_get_solution_objective(solver, &objective_value) == UNO_STATUS_SUCCESS &&
      fabs(objective_value - 306.5) < 1e-3;
   fflush(stdout);
   printf("RTLD_LOCAL driver: optimization status %d, objective %g\n", (int)optimization_status, objective_value);
   p_uno_destroy_solver(solver);
   p_uno_destroy_model(model);
   return solved ? 0 : 1;
}
