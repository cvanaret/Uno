// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "unopy.hpp"
#include "Uno.hpp"
#include "tools/Exceptions.hpp"

namespace py = pybind11;

namespace uno {
   void define_Model(py::module& module);
   void define_Result(py::module& module);
   void define_UnoSolver(py::module& module);
   void define_Constants(py::module& module);

   // unopy module definition
   PYBIND11_MODULE(unopy, module) {
      std::string description = "Python bindings to Uno ";
      description.append(Uno::current_version());
      description.append(", a solver for nonlinearly constrained optimization");
      module.doc() = description;

      module.def("current_uno_version", &Uno::current_version);

      // raised by a callback (model evaluation or solver callback) to stop Uno immediately with USER_TERMINATION
      static py::exception<UserTermination> user_termination(module, "UserTermination", PyExc_Exception);
      user_termination.attr("__doc__") = "Raise it in a callback (model evaluation or solver callback) to stop Uno "
         "immediately. optimize() then returns the last accepted iterate with OptimizationStatus.USER_TERMINATION.";
      user_termination_type() = user_termination;

      // raised by a model callback to signal that the function cannot be evaluated at the given point
      static py::exception<PythonEvaluationError> evaluation_error(module, "EvaluationError", PyExc_Exception);
      evaluation_error.attr("__doc__") = "Raise it in a model callback when the function cannot be evaluated at the "
         "given point: Uno recovers (e.g. by backtracking). ArithmeticError and ValueError are treated alike. Any other "
         "exception stops Uno and is raised by optimize().";
      evaluation_error_type() = evaluation_error;

      // Uno's exception types derive from std::logic_error (see tools/Exceptions.hpp), which pybind11 would translate
      // into a RuntimeError: raise the Python exceptions of the standard types they replace
      py::register_exception_translator([](std::exception_ptr exception) {
         try {
            if (exception) {
               std::rethrow_exception(exception);
            }
         }
         catch (const InvalidArgument& error) {
            PyErr_SetString(PyExc_ValueError, error.what());
         }
         catch (const OutOfRange& error) {
            PyErr_SetString(PyExc_IndexError, error.what());
         }
      });

      define_Model(module);
      define_Result(module);
      define_UnoSolver(module);
      define_Constants(module);
   }
} // namespace