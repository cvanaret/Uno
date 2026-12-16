// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include "optimization/Result.hpp"

namespace py = pybind11;

namespace uno {
   // owning, writeable numpy copy of a double container. A copy (rather than a zero-copy view) keeps Result's internal
   // vectors safe from mutation and lets consumers such as pyOptSparse scale the returned arrays in place
   template <typename DoubleContainer>
   py::array_t<double> to_owned_array(const DoubleContainer& vector) {
      return py::array_t<double>(static_cast<py::ssize_t>(vector.size()), vector.data());
   }

   void define_Result(py::module& module) {
      py::class_<Result>(module, "Result")
      // attributes
      .def_readonly("optimization_status", &Result::optimization_status)
      .def_readonly("solution_status", &Result::solution_status)
      .def_readonly("solution_objective", &Result::solution_objective)
      .def_readonly("solution_primal_feasibility", &Result::solution_primal_feasibility)
      .def_readonly("solution_stationarity", &Result::solution_stationarity)
      .def_readonly("solution_complementarity", &Result::solution_complementarity)
      .def_property_readonly("primal_solution", [](const Result& result) {
         return to_owned_array(result.primal_solution);
      })
      .def_property_readonly("constraint_dual_solution", [](const Result& result) {
         return to_owned_array(result.constraint_dual_solution);
      })
      .def_property_readonly("lower_bound_dual_solution", [](const Result& result) {
         return to_owned_array(result.lower_bound_dual_solution);
      })
      .def_property_readonly("upper_bound_dual_solution", [](const Result& result) {
         return to_owned_array(result.upper_bound_dual_solution);
      })
      .def_property_readonly("solution_constraints", [](const Result& result) {
         return to_owned_array(result.constraint_values);
      })
      .def_readonly("number_iterations", &Result::number_iterations)
      .def_property_readonly("solve_time", [](const Result& result) {
         return result.timers.solve.get_duration();
      }, "Wall-clock time of the optimization (in seconds)")
      // old name of solve_time
      .def_property_readonly("cpu_time", [](const Result& result) {
         if (PyErr_WarnEx(PyExc_DeprecationWarning, "Result.cpu_time is a wall-clock time: use Result.solve_time", 1) != 0) {
            throw py::error_already_set(); // the warnings are turned into errors
         }
         return result.timers.solve.get_duration();
      }, "Deprecated: use solve_time")
      .def_readonly("number_objective_evaluations", &Result::number_objective_evaluations)
      .def_readonly("number_constraint_evaluations", &Result::number_constraint_evaluations)
      .def_readonly("number_objective_gradient_evaluations", &Result::number_objective_gradient_evaluations)
      .def_readonly("number_jacobian_evaluations", &Result::number_jacobian_evaluations)
      .def_readonly("number_hessian_evaluations", &Result::number_hessian_evaluations)
      .def_readonly("number_subproblems_solved", &Result::number_subproblems_solved);

      py::enum_<OptimizationStatus>(module, "OptimizationStatus")
      .value("SUCCESS", OptimizationStatus::SUCCESS)
      .value("ITERATION_LIMIT", OptimizationStatus::ITERATION_LIMIT)
      .value("TIME_LIMIT", OptimizationStatus::TIME_LIMIT)
      .value("EVALUATION_ERROR", OptimizationStatus::EVALUATION_ERROR)
      .value("ALGORITHMIC_ERROR", OptimizationStatus::ALGORITHMIC_ERROR)
      .value("USER_TERMINATION", OptimizationStatus::USER_TERMINATION)
      .value("USER_INTERRUPTION", OptimizationStatus::USER_INTERRUPTION)
      .value("STAGNATION", OptimizationStatus::STAGNATION);

      py::enum_<SolutionStatus>(module, "SolutionStatus")
      .value("NOT_OPTIMAL", SolutionStatus::NOT_OPTIMAL)
      .value("FEASIBLE_KKT_POINT", SolutionStatus::FEASIBLE_KKT_POINT)
      .value("FEASIBLE_FJ_POINT", SolutionStatus::FEASIBLE_FJ_POINT)
      .value("INFEASIBLE_STATIONARY_POINT", SolutionStatus::INFEASIBLE_STATIONARY_POINT)
      .value("FEASIBLE_SMALL_STEP", SolutionStatus::FEASIBLE_SMALL_STEP)
      .value("INFEASIBLE_SMALL_STEP", SolutionStatus::INFEASIBLE_SMALL_STEP)
      .value("DIVERGING_ITERATE", SolutionStatus::DIVERGING_ITERATE)
      .value("UNBOUNDED_OBJECTIVE", SolutionStatus::UNBOUNDED_OBJECTIVE);
   }
} // namespace