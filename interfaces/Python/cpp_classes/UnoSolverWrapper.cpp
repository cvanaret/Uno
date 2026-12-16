// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <array>
#include <cstdint>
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
         std::optional<TerminationCallback>& termination_callback, std::exception_ptr& callback_error):
      UserCallbacks(), notify_acceptable_iterate_callback(notify_acceptable_iterate_callback),
      termination_callback(termination_callback), callback_error(callback_error) { }

   void UnopyUserCallbacks::notify_acceptable_iterate(const Vector<double>& primals, const Multipliers& multipliers,
         double objective_multiplier, double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) {
      if (this->notify_acceptable_iterate_callback.has_value()) {
         const auto primals_py = input_array(primals.data(), primals.size());
         const auto lower_bound_multipliers_py = input_array(multipliers.lower_bounds.data(), multipliers.lower_bounds.size());
         const auto upper_bound_multipliers_py = input_array(multipliers.upper_bounds.data(), multipliers.upper_bounds.size());
         const auto constraint_multipliers_py = input_array(multipliers.constraints.data(), multipliers.constraints.size());
         try {
            (*this->notify_acceptable_iterate_callback)(primals_py, lower_bound_multipliers_py, upper_bound_multipliers_py,
               constraint_multipliers_py, objective_multiplier, primal_feasibility_residual, stationarity_residual,
               complementarity_residual);
         }
         catch (...) {
            this->stop_optimization();
         }
      }
   }

   bool UnopyUserCallbacks::termination(const Vector<double>& primals, const Multipliers& multipliers,
         double objective_multiplier, double primal_feasibility_residual, double stationarity_residual,
         double complementarity_residual) {
      if (this->termination_callback.has_value()) {
         const auto primals_py = input_array(primals.data(), primals.size());
         const auto lower_bound_multipliers_py = input_array(multipliers.lower_bounds.data(), multipliers.lower_bounds.size());
         const auto upper_bound_multipliers_py = input_array(multipliers.upper_bounds.data(), multipliers.upper_bounds.size());
         const auto constraint_multipliers_py = input_array(multipliers.constraints.data(), multipliers.constraints.size());
         try {
            return (*this->termination_callback)(primals_py, lower_bound_multipliers_py, upper_bound_multipliers_py,
               constraint_multipliers_py, objective_multiplier, primal_feasibility_residual, stationarity_residual,
               complementarity_residual);
         }
         catch (...) {
            this->stop_optimization();
         }
      }
      return false;
   }

   // an exception raised by a callback, or a conversion error of the value that it returns, stops the optimization and is
   // raised by optimize (the first one). To be called in a catch block
   void UnopyUserCallbacks::stop_optimization() const {
      try {
         throw;
      }
      catch (const UserTermination&) {
         throw;
      }
      catch (...) {
         if (!this->callback_error) {
            this->callback_error = std::current_exception();
         }
         throw UserTermination();
      }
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
      this->invalidate_solve_options();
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

   void UnoSolverWrapper::invalidate_solve_options() {
      this->options_consistent_with_solve = false;
      this->solve_options = Options{};
      this->option_overrides.clear();
      ++this->options_version;
   }

   py::object UnoSolverWrapper::get_option(const std::string& option_name) const {
      const OptionType type = Options::get_option_type(option_name); // throws OptionNotFound
      // after an optimization, a (string) option overridden by the solver has the value used by the solver
      if (this->options_consistent_with_solve) {
         for (const OptionOverride& option_override: this->option_overrides) {
            if (option_override.option_name == option_name) {
               return py::str(option_override.new_value);
            }
         }
      }
      // after an optimization, the options used by the optimization. Otherwise, the user options, then the preset
      // options, then the default options
      const std::array<const Options*, 3> sources = this->options_consistent_with_solve ?
         std::array<const Options*, 3>{&this->solve_options, nullptr, nullptr} :
         std::array<const Options*, 3>{&this->user_options, &this->preset_options, &this->default_options};
      for (const Options* options: sources) {
         if (options != nullptr && options->contains(option_name)) {
            switch (type) {
               case OptionType::INTEGER:
                  return py::int_(options->get_int(option_name));
               case OptionType::DOUBLE:
                  return py::float_(options->get_double(option_name));
               case OptionType::BOOL:
                  return py::bool_(options->get_bool(option_name));
               case OptionType::STRING:
                  return py::str(options->get_string(option_name));
            }
            throw std::logic_error("Unknown option type");
         }
      }
      // an option without a value (no default and not set)
      return py::none();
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
      // the options of a previous optimization do not correspond to this optimization (even if it fails)
      this->invalidate_solve_options();
      const std::uint64_t options_version = this->options_version;
      // the logger stream and the callbacks cannot be replaced until the end of the optimization
      struct OptimizingFlag {
         bool& optimizing;
         explicit OptimizingFlag(bool& optimizing): optimizing(optimizing) { this->optimizing = true; }
         ~OptimizingFlag() { this->optimizing = false; }
         OptimizingFlag(const OptimizingFlag&) = delete;
         OptimizingFlag& operator=(const OptimizingFlag&) = delete;
      };
      const OptimizingFlag optimizing_flag{this->optimizing};
      // an incomplete model would silently be evaluated as zero functions or derivatives
      if (const std::optional<std::string> missing_element = user_model.find_missing_element()) {
         throw std::invalid_argument(*missing_element);
      }
      // invalid data (e.g. crossed bounds) would make Uno return a wrong result
      if (const std::optional<std::string> invalid_element = user_model.find_invalid_element()) {
         throw std::invalid_argument(*invalid_element);
      }
      // an exception raised by a callback that stops the optimization is raised by optimize
      std::exception_ptr callback_error{};
      // create an instance of PythonModel, a subclass of Model
      const PythonModel model{user_model, callback_error};

      // the output of the optimization goes to the logger stream of this solver (if any), with the logger level of its
      // options; both are restored at the end of the optimization
      const LoggerScope logger_scope(Logger::parse_level(this->user_options.get_string_optional("logger").value_or(
         this->default_options.get_string("logger"))), this->ostream.get());

      // defaults -> preset -> user options
      Options full_options = this->default_options;
      const std::string preset = this->user_options.get_string_optional("preset").value_or(this->default_options.get_string("preset"));
      if (preset == "auto") {
         Presets::set(model, full_options, preset, this->user_options);
      }
      else {
         full_options.overwrite(this->preset_options);
      }
      full_options.overwrite(this->user_options);

      this->user_options.print("User options");

      // solve the model
      UnopyUserCallbacks callbacks{this->notify_acceptable_iterate_callback, this->termination_callback, callback_error};
      Result result = this->uno_solver.solve(model, full_options, callbacks);
      Logger::flush(); // push a partial line (if any) to the Python stream
      // keep the options used by the optimization, so that get_option can return them (including the values picked by
      // the "auto" preset and the options overridden by the solver), unless the options were modified during the
      // optimization (e.g. from a callback)
      if (this->options_version == options_version) {
         this->solve_options = std::move(full_options);
         this->option_overrides = result.option_overrides;
         this->options_consistent_with_solve = true;
      }
      // an exception raised by a solver callback is raised by optimize
      if (callback_error) {
         std::rethrow_exception(callback_error);
      }
      return result;
   }

   const std::string& UnoSolverWrapper::get_method_description() const {
      return this->uno_solver.get_method_description();
   }
} // namespace
