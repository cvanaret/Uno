// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/functional.h>
#include <pybind11/stl.h>
#include <memory>
#include <stdexcept>
#include <string>
#include "../cpp_classes/PythonModel.hpp"
#include "../cpp_classes/UnoSolverWrapper.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Strings.hpp"

namespace py = pybind11;

namespace uno {
   void define_UnoSolver(py::module& module) {
      py::class_<UnoSolverWrapper>(module, "UnoSolver")
      // constructor
      .def(py::init<>(), "Constructor")

      // methods
      .def("set_option", [](UnoSolverWrapper& solver, const std::string& option_name, bool option_value) {
         const auto type = Options::option_types.find(option_name);
         if (type != Options::option_types.end()) { // key found
            if (type->second == OptionType::BOOL) { // correct type
               solver.user_options.set_bool(option_name, option_value);
               solver.invalidate_solve_options();
            }
            else { // incorrect type
               throw py::type_error(option_name + " is not of type bool");
            }
         }
         else { // key not found
            throw py::key_error(abbreviate(option_name) + " does not exist");
         }
      }, py::arg("option_name"), py::arg("option_value"))

      .def("set_option", [](UnoSolverWrapper& solver, const std::string& option_name, uno_int option_value) {
         const auto type = Options::option_types.find(option_name);
         if (type != Options::option_types.end()) { // key found
            if (type->second == OptionType::INTEGER) { // correct type
               solver.user_options.set_integer(option_name, option_value);
               solver.invalidate_solve_options();
            }
            else { // incorrect type
               throw py::type_error(option_name + " is not of type int");
            }
         }
         else { // key not found
            throw py::key_error(abbreviate(option_name) + " does not exist");
         }
      }, py::arg("option_name"), py::arg("option_value"))

      .def("set_option", [](UnoSolverWrapper& solver, const std::string& option_name, double option_value) {
         const auto type = Options::option_types.find(option_name);
         if (type != Options::option_types.end()) { // key found
            if (type->second == OptionType::DOUBLE) { // correct type
               solver.user_options.set_double(option_name, option_value);
               solver.invalidate_solve_options();
            }
            else { // incorrect type
               throw py::type_error(option_name + " is not of type double");
            }
         }
         else { // key not found
            throw py::key_error(abbreviate(option_name) + " does not exist");
         }
      }, py::arg("option_name"), py::arg("option_value"))

      .def("set_option", [](UnoSolverWrapper& solver, const std::string& option_name, std::string option_value) {
         const auto type = Options::option_types.find(option_name);
         if (type != Options::option_types.end()) { // key found
            if (type->second == OptionType::STRING) { // correct type
               if (option_name == "preset") { // setting a preset sets the corresponding options
                  solver.set_preset(std::move(option_value));
               }
               else {
                  solver.user_options.set_string(option_name, std::move(option_value));
                  solver.invalidate_solve_options();
               }
            }
            else { // incorrect type
               throw py::type_error(option_name + " is not of type string");
            }
         }
         else { // key not found
            throw py::key_error(abbreviate(option_name) + " does not exist");
         }
      }, py::arg("option_name"), py::arg("option_value"))

      .def("get_option", [](const UnoSolverWrapper& solver, const std::string& option_name) {
         if (Options::option_types.find(option_name) == Options::option_types.end()) { // key not found
            throw py::key_error(abbreviate(option_name) + " does not exist");
         }
         return solver.get_option(option_name);
      }, py::arg("option_name"), R"doc(Return the value of an option, of the type listed by unopy.options(): int, float, bool
or str (None for an option without a value).

After an optimization, and until an option is set, the value used by the optimization (unless an option was set
during the optimization, e.g. from a callback): this includes the values picked
by the "auto" preset for the model and the options overridden by the solver (e.g. the Hessian model of an LP).
Otherwise (including during an optimization, e.g. in a callback), the value set by the user, then the value of the
preset, then the default value.

Example:
    for option_name, _ in unopy.options():
        print(option_name, solver.get_option(option_name)))doc")

      .def("set_logger_stream", &UnoSolverWrapper::set_logger_stream, py::arg("stream"),
         "Redirects the output of the optimizations of this solver to a stream (an object with a write method). Each "
         "solver has its own stream: the output of solvers that have their own streams and are used concurrently does "
         "not get mixed up. Raises RuntimeError during the optimization of this solver (e.g. from a callback).")

      .def("set_preset", &UnoSolverWrapper::set_preset, py::arg("preset_name"))

      .def("set_notify_acceptable_iterate_callback", [](UnoSolverWrapper& solver, NotifyAcceptableIterateCallback callback) {
         solver.set_notify_acceptable_iterate_callback(forward_user_termination(std::move(callback)));
      }, "Sets the callback called at each acceptable iterate. Raises RuntimeError during the optimization of this "
         "solver (e.g. from a callback).")

      .def("set_termination_callback", [](UnoSolverWrapper& solver, TerminationCallback callback) {
         solver.set_termination_callback(forward_user_termination(std::move(callback)));
      }, "Sets the callback that stops the optimization when it returns True. Raises RuntimeError during the "
         "optimization of this solver (e.g. from a callback).")

      .def("optimize", [](UnoSolverWrapper& solver, const PythonUserModel& user_model) {
         return solver.optimize(user_model);
      }, py::arg("model"), "Optimize an optimization model with the Uno solver")

      .def("get_method_description", &UnoSolverWrapper::get_method_description);

      // the options with their types (the Python types accepted by UnoSolver.set_option), sorted by name
      module.def("options", []() {
         const py::module_ builtins = py::module_::import("builtins");
         const auto python_type_name = [](OptionType type) {
            switch (type) {
               case OptionType::INTEGER:
                  return "int";
               case OptionType::DOUBLE:
                  return "float";
               case OptionType::BOOL:
                  return "bool";
               case OptionType::STRING:
                  return "str";
            }
            throw std::logic_error("Unknown option type");
         };
         py::list options;
         for (const auto& [option_name, option_type]: Options::sorted_option_types()) {
            options.append(py::make_tuple(option_name, builtins.attr(python_type_name(option_type))));
         }
         return options;
      }, R"doc(Return the list of the Uno options as (name, type) pairs, sorted by name. The type is the Python type of
the values accepted by UnoSolver.set_option: int, float, bool or str.

Example:
    for option_name, option_type in unopy.options():
        print(option_name, option_type.__name__)

    option_types = dict(unopy.options())  # option name -> type)doc");
   }
} // namespace