// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/functional.h>
#include <pybind11/stl.h>
#include <optional>
#include <utility>
#include <stdexcept>
#include <string>
#include "../unopy.hpp"
#include "optimization/ProblemType.hpp"
#include "options/Options.hpp"
#include "symbolic/Range.hpp"
#include "tools/Infinity.hpp"

namespace py = pybind11;

namespace uno {
   namespace {
      // the Python interface describes the problem type by a string: "LP" (linear), "QP" (quadratic) or "NLP" (nonlinear)
      ProblemType problem_type_from_string(const std::string& problem_type) {
         if (problem_type == "LP") {
            return ProblemType::LINEAR;
         }
         else if (problem_type == "QP") {
            return ProblemType::QUADRATIC;
         }
         else if (problem_type == "NLP") {
            return ProblemType::NONLINEAR;
         }
         throw std::invalid_argument("Please specify a valid problem type: \"LP\", \"QP\" or \"NLP\".");
      }

      // as in the C API, a model has at least one variable
      uno_int checked_number_variables(uno_int number_variables) {
         if (number_variables <= 0) {
            throw std::invalid_argument("The number of variables must be positive.");
         }
         return number_variables;
      }

      // the entries of a sparsity pattern (0-based) must lie within the (number_rows x number_columns) matrix
      void check_sparsity(const std::vector<uno_int>& row_indices, const std::vector<uno_int>& column_indices,
            uno_int number_rows, uno_int number_columns, const char* matrix_name) {
         if (const std::optional<size_t> entry = find_out_of_range_entry(row_indices.data(), column_indices.data(),
               row_indices.size(), number_rows, number_columns, 0)) {
            throw py::index_error(std::string("The ") + matrix_name + " entry " + std::to_string(*entry) + " (" +
               std::to_string(row_indices[*entry]) + ", " + std::to_string(column_indices[*entry]) + ") is out of range.");
         }
      }
   } // namespace

   void define_Model(py::module& module) {
      // evaluation context of a point, passed to the evaluation callbacks as their last argument. It is created by Uno
      // (not constructible from Python)
      py::class_<PythonEvaluationContextState, std::shared_ptr<PythonEvaluationContextState>>(module, "EvaluationContext",
         "Evaluation context of a point, passed to the evaluation callbacks as their last argument. Uno evaluates "
         "different points (e.g. the current and trial iterates) in different contexts: the callbacks can keep the "
         "quantities computed at a point in the workspace of its context. A context may be reused for another point: "
         "the callbacks must compare x with the point at which the stored quantities were computed, and recompute them "
         "if x is new. Uno destroys its contexts before optimize returns: the workspace can no longer be accessed then.")
         .def_property("workspace", &PythonEvaluationContextState::get_workspace,
            &PythonEvaluationContextState::set_workspace,
            "Any object attached to the context by the callbacks (None in a new context)");

      py::class_<PythonUserModel>(module, "Model")
      // constructor with bounds
      // https://stackoverflow.com/a/62310838/16037994
      // Python models use 0-based indexing
      .def(py::init<>([](const std::string& problem_type, uno_int number_variables, ArrayLike<double> variables_lower_bounds,
            ArrayLike<double> variables_upper_bounds) {
         PythonUserModel model(problem_type_from_string(problem_type), checked_number_variables(number_variables), 0);
         const size_t unsigned_number_variables = static_cast<size_t>(number_variables);
         model.variables_lower_bounds = to_vector(variables_lower_bounds, unsigned_number_variables, "variables_lower_bounds");
         model.variables_upper_bounds = to_vector(variables_upper_bounds, unsigned_number_variables, "variables_upper_bounds");
         model.initial_primal_iterate.resize(static_cast<size_t>(number_variables), 0.);
         return model;
      }), "Constructor")

      // constructor without bounds
      .def(py::init<>([](const std::string& problem_type, uno_int number_variables) {
         PythonUserModel model(problem_type_from_string(problem_type), checked_number_variables(number_variables), 0);
         const size_t unsigned_number_variables = static_cast<size_t>(number_variables);
         model.variables_lower_bounds.resize(unsigned_number_variables, -Inf);
         model.variables_upper_bounds.resize(unsigned_number_variables, Inf);
         model.initial_primal_iterate.resize(unsigned_number_variables, 0.);
         return model;
      }), "Constructor")

      // methods
      .def("set_name", [](PythonUserModel& user_model, std::string name) {
         if (Options::max_string_length < name.size()) {
            throw std::invalid_argument("The model name has more than " + std::to_string(Options::max_string_length) +
               " characters");
         }
         if (name.find('\0') != std::string::npos) {
            throw std::invalid_argument("The model name contains a null character");
         }
         user_model.name = std::move(name);
      })

      .def("set_variables_lower_bounds", [](PythonUserModel& user_model, ArrayLike<double> variables_lower_bounds) {
         user_model.variables_lower_bounds = to_vector(variables_lower_bounds, static_cast<size_t>(user_model.number_variables), "variables_lower_bounds");
      })

      .def("set_variables_upper_bounds", [](PythonUserModel& user_model, ArrayLike<double> variables_upper_bounds) {
         user_model.variables_upper_bounds = to_vector(variables_upper_bounds, static_cast<size_t>(user_model.number_variables), "variables_upper_bounds");
      })

      .def("set_variable_lower_bound", [](PythonUserModel& user_model, uno_int variable_index, double lower_bound) {
         if (variable_index < 0 || variable_index >= user_model.number_variables) {
            throw std::invalid_argument("Please specify a valid index.");
         }
         user_model.variables_lower_bounds[static_cast<size_t>(variable_index)] = lower_bound;
      })

      .def("set_variable_upper_bound", [](PythonUserModel& user_model, uno_int variable_index, double upper_bound) {
         if (variable_index < 0 || variable_index >= user_model.number_variables) {
            throw std::invalid_argument("Please specify a valid index.");
         }
         user_model.variables_upper_bounds[static_cast<size_t>(variable_index)] = upper_bound;
      })

      .def("set_objective", [](PythonUserModel& user_model, uno_int optimization_sense, Objective objective_function,
            ObjectiveGradient objective_gradient) {
         if (optimization_sense != UNO_MINIMIZE && optimization_sense != UNO_MAXIMIZE) {
            throw std::invalid_argument("Please specify a valid objective sense.");
         }
         user_model.optimization_sense = optimization_sense;
         user_model.objective_function = optional_callback(std::move(objective_function));
         user_model.objective_gradient = optional_callback(std::move(objective_gradient));
      })

      .def("set_constraints", [](PythonUserModel& user_model, uno_int number_constraints, Constraints constraint_functions,
            ArrayLike<double> constraints_lower_bounds, ArrayLike<double> constraints_upper_bounds,
            uno_int number_jacobian_nonzeros, ArrayLike<uno_int> jacobian_row_indices,
            ArrayLike<uno_int> jacobian_column_indices, Jacobian jacobian) {
         // as in the C API, set_constraints takes at least one constraint (a model without constraints does not call it)
         if (number_constraints <= 0) {
            throw std::invalid_argument("The number of constraints must be positive.");
         }
         if (number_jacobian_nonzeros < 0) {
            throw std::invalid_argument("The number of Jacobian nonzeros cannot be negative.");
         }
         const size_t m = static_cast<size_t>(number_constraints), nnz = static_cast<size_t>(number_jacobian_nonzeros);
         // convert everything before modifying the model, so that it is left untouched if an argument is invalid
         auto lower_bounds = to_vector(constraints_lower_bounds, m, "constraints_lower_bounds");
         auto upper_bounds = to_vector(constraints_upper_bounds, m, "constraints_upper_bounds");
         auto row_indices = to_vector(jacobian_row_indices, nnz, "jacobian_row_indices");
         auto column_indices = to_vector(jacobian_column_indices, nnz, "jacobian_column_indices");
         check_sparsity(row_indices, column_indices, number_constraints, user_model.number_variables, "Jacobian");
         user_model.number_constraints = number_constraints;
         user_model.constraint_functions = optional_callback(std::move(constraint_functions));
         user_model.constraints_lower_bounds = std::move(lower_bounds);
         user_model.constraints_upper_bounds = std::move(upper_bounds);
         user_model.number_jacobian_nonzeros = number_jacobian_nonzeros;
         user_model.jacobian_row_indices = std::move(row_indices);
         user_model.jacobian_column_indices = std::move(column_indices);
         user_model.jacobian = optional_callback(std::move(jacobian));
         // as in the C API, the initial multipliers of the previous constraints (if any) are discarded
         user_model.initial_dual_iterate.assign(m, 0.);
      })

      .def("set_constraints_lower_bounds", [](PythonUserModel& user_model, ArrayLike<double> constraints_lower_bounds) {
         user_model.constraints_lower_bounds = to_vector(constraints_lower_bounds, static_cast<size_t>(user_model.number_constraints), "constraints_lower_bounds");
      })

      .def("set_constraints_upper_bounds", [](PythonUserModel& user_model, ArrayLike<double> constraints_upper_bounds) {
         user_model.constraints_upper_bounds = to_vector(constraints_upper_bounds, static_cast<size_t>(user_model.number_constraints), "constraints_upper_bounds");
      })

      .def("set_constraint_lower_bound", [](PythonUserModel& user_model, uno_int constraint_index, double lower_bound) {
         if (constraint_index < 0 || constraint_index >= user_model.number_constraints) {
            throw std::invalid_argument("Please specify a valid index.");
         }
         user_model.constraints_lower_bounds[static_cast<size_t>(constraint_index)] = lower_bound;
      })

      .def("set_constraint_upper_bound", [](PythonUserModel& user_model, uno_int constraint_index, double upper_bound) {
         if (constraint_index < 0 || constraint_index >= user_model.number_constraints) {
            throw std::invalid_argument("Please specify a valid index.");
         }
         user_model.constraints_upper_bounds[static_cast<size_t>(constraint_index)] = upper_bound;
      })

      .def("set_lagrangian_hessian", [](PythonUserModel& user_model, uno_int number_hessian_nonzeros, char hessian_triangular_part,
            ArrayLike<uno_int> hessian_row_indices, ArrayLike<uno_int> hessian_column_indices, Hessian lagrangian_hessian) {
         if (number_hessian_nonzeros < 0) {
            throw std::invalid_argument("The number of Lagrangian Hessian nonzeros cannot be negative.");
         }
         if (hessian_triangular_part != UNO_LOWER_TRIANGLE && hessian_triangular_part != UNO_UPPER_TRIANGLE) {
            throw std::invalid_argument("Please specify a correct Hessian triangle.");
         }

         // the whole Hessian is replaced: an empty Hessian (no nonzeros) is an explicit zero matrix, and does not change
         // the problem type declared by the user
         const size_t nnz = static_cast<size_t>(number_hessian_nonzeros);
         auto row_indices = to_vector(hessian_row_indices, nnz, "hessian_row_indices");
         auto column_indices = to_vector(hessian_column_indices, nnz, "hessian_column_indices");
         check_sparsity(row_indices, column_indices, user_model.number_variables, user_model.number_variables,
            "Lagrangian Hessian");
         // we only maintain the lower triangle. The Hessian is symmetric: an entry given in the other triangle than
         // the declared one is the same matrix entry, and is mirrored into the lower triangle
         for (size_t index: Range(nnz)) {
            if (row_indices[index] < column_indices[index]) {
               std::swap(row_indices[index], column_indices[index]);
            }
         }
         // the model is modified only once the arguments are valid
         user_model.number_hessian_nonzeros = number_hessian_nonzeros;
         user_model.hessian_row_indices = std::move(row_indices);
         user_model.hessian_column_indices = std::move(column_indices);
         user_model.hessian_triangular_part = UNO_LOWER_TRIANGLE;
         user_model.lagrangian_hessian = optional_callback(std::move(lagrangian_hessian));
      })

      .def("set_jacobian_operator", [](PythonUserModel& user_model, JacobianOperator jacobian_operator) {
         user_model.jacobian_operator = optional_callback(std::move(jacobian_operator));
      })

      .def("set_jacobian_transposed_operator", [](PythonUserModel& user_model, JacobianTransposedOperator jacobian_transposed_operator) {
         user_model.jacobian_transposed_operator = optional_callback(std::move(jacobian_transposed_operator));
      })

      .def("set_lagrangian_hessian_operator", [](PythonUserModel& user_model, HessianOperator lagrangian_hessian_operator) {
         user_model.lagrangian_hessian_operator = optional_callback(std::move(lagrangian_hessian_operator));
      })

      .def("set_lagrangian_sign_convention", [](PythonUserModel& user_model, uno_int lagrangian_sign_convention) {
         if (lagrangian_sign_convention != UNO_MULTIPLIER_NEGATIVE && lagrangian_sign_convention != UNO_MULTIPLIER_POSITIVE) {
            throw std::invalid_argument("Please specify a correct Lagrangian sign convention.");
         }
         user_model.lagrangian_sign_convention = lagrangian_sign_convention;
      })

      .def("set_initial_primal_iterate", [](PythonUserModel& user_model, ArrayLike<double> initial_primal_iterate) {
         user_model.initial_primal_iterate = to_vector(initial_primal_iterate, static_cast<size_t>(user_model.number_variables), "initial_primal_iterate");
      })

      .def("set_initial_dual_iterate", [](PythonUserModel& user_model, ArrayLike<double> initial_dual_iterate) {
         user_model.initial_dual_iterate = to_vector(initial_dual_iterate, static_cast<size_t>(user_model.number_constraints), "initial_dual_iterate");
      });
   }
} // namespace
