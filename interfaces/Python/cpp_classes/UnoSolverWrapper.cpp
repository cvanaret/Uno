// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <memory>
#include <stdexcept>
#include <string>
#include "UnoSolverWrapper.hpp"
#include "model/Model.hpp"
#include "optimization/UserTermination.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Presets.hpp"
#include "options/Options.hpp"
#include "tools/Logger.hpp"

namespace uno {
   UnopyUserCallbacks::UnopyUserCallbacks(std::optional<NotifyAcceptableIterateCallback>& notify_acceptable_iterate_callback,
         std::optional<TerminationCallback>& termination_callback, std::optional<py::error_already_set>& callback_error):
      UserCallbacks(), notify_acceptable_iterate_callback(notify_acceptable_iterate_callback),
      termination_callback(termination_callback), callback_error(callback_error) { }

   void UnopyUserCallbacks::notify_acceptable_iterate(const Vector<double>& primals, const Multipliers& multipliers,
         double objective_multiplier, double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) {
      if (this->notify_acceptable_iterate_callback.has_value()) {
         const auto primals_py = input_view(primals.data(), primals.size());
         const auto lower_bound_multipliers_py = input_view(multipliers.lower_bounds.data(), multipliers.lower_bounds.size());
         const auto upper_bound_multipliers_py = input_view(multipliers.upper_bounds.data(), multipliers.upper_bounds.size());
         const auto constraint_multipliers_py = input_view(multipliers.constraints.data(), multipliers.constraints.size());
         try {
            (*this->notify_acceptable_iterate_callback)(primals_py, lower_bound_multipliers_py, upper_bound_multipliers_py,
               constraint_multipliers_py, objective_multiplier, primal_feasibility_residual, stationarity_residual,
               complementarity_residual);
         }
         catch (const py::error_already_set& error) {
            // raised by optimize
            this->callback_error = error;
            throw UserTermination();
         }
      }
   }

   bool UnopyUserCallbacks::termination(const Vector<double>& primals, const Multipliers& multipliers,
         double objective_multiplier, double primal_feasibility_residual, double stationarity_residual,
         double complementarity_residual) {
      if (this->termination_callback.has_value()) {
         const auto primals_py = input_view(primals.data(), primals.size());
         const auto lower_bound_multipliers_py = input_view(multipliers.lower_bounds.data(), multipliers.lower_bounds.size());
         const auto upper_bound_multipliers_py = input_view(multipliers.upper_bounds.data(), multipliers.upper_bounds.size());
         const auto constraint_multipliers_py = input_view(multipliers.constraints.data(), multipliers.constraints.size());
         try {
            return (*this->termination_callback)(primals_py, lower_bound_multipliers_py, upper_bound_multipliers_py,
               constraint_multipliers_py, objective_multiplier, primal_feasibility_residual, stationarity_residual,
               complementarity_residual);
         }
         catch (const py::error_already_set& error) {
            // raised by optimize
            this->callback_error = error;
            throw UserTermination();
         }
      }
      return false;
   }

   UnoSolverWrapper::UnoSolverWrapper() {
      DefaultOptions::load(this->default_options);
   }

   // the logger refers to *this->ostream only during optimize (LoggerScope): nothing to reset
   UnoSolverWrapper::~UnoSolverWrapper() = default;

   // single entry point for the preset, used by both set_preset and set_option("preset", ...)
   void UnoSolverWrapper::set_preset(std::string preset) {
      this->validate_preset(preset);
      this->user_options.set_string("preset", std::move(preset));
      this->refresh_preset_options();
   }

   void UnoSolverWrapper::validate_preset(const std::string& preset) {
      if (preset != "auto") {
         Presets::from_string(preset); // throws on an unknown preset
      }
   }

   void UnoSolverWrapper::refresh_preset_options() {
      Options new_preset_options;
      const std::string preset = this->user_options.get_string_optional("preset").value_or(this->default_options.get_string("preset"));
      if (preset != "auto") {
         Presets::set(new_preset_options, preset);
      }
      this->preset_options = std::move(new_preset_options);
   }

   void UnoSolverWrapper::check_not_optimizing(const char* action) const {
      if (this->optimizing) {
         throw std::runtime_error(std::string{action} + " cannot be called during the optimization of the solver");
      }
   }

   void UnoSolverWrapper::set_logger_stream(py::object python_stream) {
      // the stream in use would be destroyed
      this->check_not_optimizing("set_logger_stream");
      this->stream_buffer = std::make_unique<PythonStreamBuffer>(python_stream);
      this->stream = std::move(python_stream);  // keep Python object alive
      this->ostream = std::make_unique<std::ostream>(this->stream_buffer.get());
   }

   void UnoSolverWrapper::set_notify_acceptable_iterate_callback(NotifyAcceptableIterateCallback notify_acceptable_iterate_callback) {
      // the callback in use would be destroyed
      this->check_not_optimizing("set_notify_acceptable_iterate_callback");
      this->notify_acceptable_iterate_callback = std::move(notify_acceptable_iterate_callback);
   }

   void UnoSolverWrapper::set_termination_callback(TerminationCallback termination_callback) {
      // the callback in use would be destroyed
      this->check_not_optimizing("set_termination_callback");
      this->termination_callback = std::move(termination_callback);
   }

   Result UnoSolverWrapper::optimize(const PythonUserModel& user_model) {
      this->check_not_optimizing("optimize");
      // the logger stream and the callbacks cannot be replaced until the end of the optimization
      struct OptimizingFlag {
         bool& optimizing;
         explicit OptimizingFlag(bool& optimizing): optimizing(optimizing) { this->optimizing = true; }
         ~OptimizingFlag() { this->optimizing = false; }
         OptimizingFlag(const OptimizingFlag&) = delete;
         OptimizingFlag& operator=(const OptimizingFlag&) = delete;
      };
      const OptimizingFlag optimizing_flag{this->optimizing};
      // create an instance of PythonModel, a subclass of Model
      const PythonModel model{user_model};

      // the output of the optimization goes to the logger stream of this solver (if any), with the logger level of its
      // options; both are restored at the end of the optimization
      const LoggerScope logger_scope(Logger::parse_level(this->user_options.get_string_optional("logger").value_or(
         this->default_options.get_string("logger"))), this->ostream.get());

      // defaults -> preset -> user options
      Options full_options = this->default_options;
      const std::string preset = this->user_options.get_string_optional("preset").value_or(this->default_options.get_string("preset"));
      if (preset == "auto") {
         Presets::set(model, full_options, preset);
      }
      else {
         full_options.overwrite(this->preset_options);
      }
      full_options.overwrite(this->user_options);

      this->user_options.print("User options");

      // solve the model
      std::optional<py::error_already_set> callback_error{};
      UnopyUserCallbacks callbacks{this->notify_acceptable_iterate_callback, this->termination_callback, callback_error};
      Result result = this->uno_solver.solve(model, full_options, callbacks);
      Logger::flush(); // push a partial line (if any) to the Python stream
      // an exception raised by a solver callback is raised by optimize
      if (callback_error.has_value()) {
         throw *callback_error;
      }
      return result;
   }

   const std::string& UnoSolverWrapper::get_method_description() const {
      return this->uno_solver.get_method_description();
   }
} // namespace
