// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_UNOSOLVERWRAPPER_H
#define UNO_UNOSOLVERWRAPPER_H

#include <cstdint>
#include <optional>
#include "Uno.hpp"
#include "options/Options.hpp"
#include "tools/UserCallbacks.hpp"
#include "PythonModel.hpp"
#include "PythonStreamBuffer.hpp"
#include "../unopy.hpp"

namespace uno {
   // a Python exception raised by a solver callback (other than unopy.UserTermination) is stored in "callback_error",
   // and stops the optimization (uno::UserTermination): optimize raises it once Uno returns
   class UnopyUserCallbacks: public UserCallbacks {
   public:
      UnopyUserCallbacks(std::optional<NotifyAcceptableIterateCallback>& notify_acceptable_iterate_callback,
         std::optional<TerminationCallback>& termination_callback, std::exception_ptr& callback_error);

      void notify_acceptable_iterate(const Vector<double>& primals, const Multipliers& multipliers, double objective_multiplier,
            double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) override;

      bool termination(const Vector<double>& /*primals*/, const Multipliers& /*multipliers*/, double /*objective_multiplier*/,
            double /*primal_feasibility_residual*/, double /*stationarity_residual*/, double /*complementarity_residual*/) override;

      // without Python callbacks, Uno does not map the iterates to the space of the model
      [[nodiscard]] bool is_active() const override {
         return this->is_notification_active() || this->is_termination_active();
      }
      [[nodiscard]] bool is_notification_active() const override {
         return this->notify_acceptable_iterate_callback.has_value();
      }
      [[nodiscard]] bool is_termination_active() const override {
         return this->termination_callback.has_value();
      }

   protected:
      std::optional<NotifyAcceptableIterateCallback>& notify_acceptable_iterate_callback;
      std::optional<TerminationCallback>& termination_callback;
      std::exception_ptr& callback_error;

      [[noreturn]] void stop_optimization() const;
   };

   class UnoSolverWrapper {
   public:
      Uno uno_solver{};
      Options user_options{};
      Options preset_options{};
      Options default_options{};

      UnoSolverWrapper();
      ~UnoSolverWrapper();

      void set_preset(std::string preset);
      void validate_preset(const std::string& preset);
      void refresh_preset_options();
      // the options used by the last optimization no longer correspond to the options of the solver
      void invalidate_solve_options();
      // after an optimization (and until the options are modified), the value used by the optimization. Otherwise, the
      // user value, then the preset value, then the default value. Throws OptionNotFound if the option does not exist
      [[nodiscard]] py::object get_option(const std::string& option_name) const;

      void set_logger_stream(py::object py_stream);
      void set_notify_acceptable_iterate_callback(NotifyAcceptableIterateCallback notify_acceptable_iterate_callback);
      void set_termination_callback(TerminationCallback termination_callback);
      [[nodiscard]] Result optimize(const PythonUserModel& user_model);
      [[nodiscard]] const std::string& get_method_description() const;

   private:
      py::object stream;
      std::unique_ptr<PythonStreamBuffer> stream_buffer;
      std::unique_ptr<std::ostream> ostream;
      std::optional<NotifyAcceptableIterateCallback> notify_acceptable_iterate_callback{};
      std::optional<TerminationCallback> termination_callback{};
      // an optimization is in progress: its logger stream and callbacks are in use
      bool optimizing{false};
      // the options used by the last optimization (including the values picked by the "auto" preset) and the options
      // overridden by the solver. Valid only if options_consistent_with_solve
      Options solve_options{};
      std::vector<OptionOverride> option_overrides{};
      // true only after an optimization, false whenever new options are set
      bool options_consistent_with_solve{false};
      // incremented whenever the options are modified: options modified during an optimization (e.g. from a callback)
      // do not correspond to the optimization
      std::uint64_t options_version{0};

      // throws if an optimization is in progress (e.g. if called from a callback)
      void check_not_optimizing(const char* action) const;
   };
} // namespace

#endif // UNO_UNOSOLVERWRAPPER_H