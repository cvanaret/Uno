// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <optional>
#include <stdexcept>
#include <string>
#include "SymmetricIndefiniteLinearSolverFactory.hpp"
#include "DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ScalingStrategy.hpp"
#include "linear_algebra/Vector.hpp"
#include "options/Options.hpp"
#include "tools/Exceptions.hpp"

#if defined(HAS_HSL) || defined(HAS_MA57)
#include "ingredients/subproblem_solvers/MA57/MA57Solver.hpp"
#endif

#if defined(HAS_HSL) || defined(HAS_MA27)
#include "ingredients/subproblem_solvers/MA27/MA27Solver.hpp"
#endif

#ifdef HAS_MA86
#include "ingredients/subproblem_solvers/MA86/MA86Solver.hpp"
#endif

// linked libhsl (not with runtime loading): LIBHSL_isfunctional is optional, the libhsl may be swapped with a library
// that does not provide it (e.g. libcoinhsl)
#if defined(HAS_HSL) && !defined(HSL_RUNTIME_LOADING)
#include "ingredients/subproblem_solvers/HSL/LinkedHSL.hpp"
#endif

#ifdef HSL_RUNTIME_LOADING
#include "ingredients/subproblem_solvers/HSL/HSLLoader.hpp"
#endif

#ifdef HAS_MUMPS
#include "ingredients/subproblem_solvers/MUMPS/MUMPSSolver.hpp"
#endif

#ifdef HAS_SPRAL
#include "ingredients/subproblem_solvers/SSIDS/SSIDSSolver.hpp"
#endif

#ifdef HAS_HIPO
#include "ingredients/subproblem_solvers/HiPO/HiPOSolver.hpp"
#endif

#ifdef HAS_SMF
#include "ingredients/subproblem_solvers/SMF/SMFSolver.hpp"
#endif

namespace uno {
   namespace {
      std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> create_solver(const Options& options);

      // options without the defaults (e.g. a standalone linear solver): no scaling
      LinearSystemScalingParameters read_scaling_parameters(const Options& options) {
         LinearSystemScalingParameters parameters;
         parameters.method = linear_system_scaling_method_from_string(options.get_string_optional("linear_system_scaling").value_or("none"));
         parameters.on_demand = options.get_bool_optional("linear_system_scaling_on_demand").value_or(parameters.on_demand);
         parameters.fill_growth_threshold = options.get_double_optional("linear_system_scaling_fill_growth_threshold")
            .value_or(parameters.fill_growth_threshold);
         parameters.fill_growth_minimum_entries = static_cast<size_t>(options.get_unsigned_int_optional(
            "linear_system_scaling_fill_growth_minimum_entries").value_or(parameters.fill_growth_minimum_entries));
         parameters.delayed_pivots_threshold = options.get_double_optional("linear_system_scaling_delayed_pivots_threshold")
            .value_or(parameters.delayed_pivots_threshold);
         return parameters;
      }
   } // namespace

   std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> SymmetricIndefiniteLinearSolverFactory::create(
         const Options& options, bool allow_scaling) {
      const LinearSystemScalingParameters parameters = read_scaling_parameters(options);
      // the solvers' own scalings (MA57_use_scaling, MUMPS_use_scaling) are independent of Uno's scaling
      auto linear_solver = create_solver(options);
      if (allow_scaling && parameters.method != LinearSystemScalingMethod::NONE) {
         linear_solver->set_scaling_strategy(std::make_unique<ScalingStrategy>(parameters));
      }
      return linear_solver;
   }

   namespace {
   std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> create_solver(const Options& options) {
#ifdef HSL_RUNTIME_LOADING
      // honor the requested HSL library name before the *_symbols_available() functions trigger the (cached) load
      load_hsl_library(options.get_string_optional("libhsl_path").value_or(""));
#endif
      // the linear solver set by the user (or the preset), otherwise the default linear solver
      std::string linear_solver;
      if (const std::optional<std::string> selected_solver = options.get_string_optional("linear_solver")) {
         linear_solver = *selected_solver;
      }
      else if (const std::optional<std::string> default_solver = SymmetricIndefiniteLinearSolverFactory::default_solver(options)) {
         linear_solver = *default_solver;
      }
      else {
         throw InvalidArgument("No linear solver is available in this build of Uno");
      }
#if defined(HAS_HSL) || defined(HAS_MA57)
      if (linear_solver == "MA57"
   #if defined(HSL_RUNTIME_LOADING)
         && ma57_symbols_available()
   #elif defined(HAS_HSL)
         && linked_hsl_is_functional()
   #endif
            ) {
         return std::make_unique<MA57Solver>(options.get_bool_optional("MA57_use_scaling").value_or(false));
      }
#endif

#if defined(HAS_HSL) || defined(HAS_MA27)
      if (linear_solver == "MA27"
   #if defined(HSL_RUNTIME_LOADING)
         && ma27_symbols_available()
   #elif defined(HAS_HSL)
         && linked_hsl_is_functional()
   #endif
      ) {
         return std::make_unique<MA27Solver>();
      }
#endif // HAS_HSL || HAS_MA27

#ifdef HAS_MA86
      if (linear_solver == "MA86"
   #if defined(HSL_RUNTIME_LOADING)
         && ma86_symbols_available()
   #elif defined(HAS_HSL)
         && linked_hsl_is_functional()
   #endif
      ) {
         return std::make_unique<MA86Solver>(Indexing::C_indexing);
      }
#endif

#ifdef HAS_MUMPS
      if (linear_solver == "MUMPS") {
         return std::make_unique<MUMPSSolver>(options.get_bool_optional("MUMPS_use_scaling").value_or(true));
      }
#endif
#ifdef HAS_SPRAL
      if (linear_solver == "SSIDS") {
         return std::make_unique<SSIDSSolver>();
      }
#endif
#ifdef HAS_HIPO
      // two possible cases
      if (linear_solver == "HIPO" || linear_solver == "HiPO") {
         return std::make_unique<HiPOSolver>();
      }
#endif
#ifdef HAS_SMF
      if (linear_solver == "SMF") {
         return std::make_unique<SMFSolver>();
      }
#endif
      // the HSL solver is supported by this build, but the HSL library is not functional
      bool supported_hsl_solver = false;
#if defined(HAS_HSL) || defined(HAS_MA57)
      supported_hsl_solver = supported_hsl_solver || (linear_solver == "MA57");
#endif
#if defined(HAS_HSL) || defined(HAS_MA27)
      supported_hsl_solver = supported_hsl_solver || (linear_solver == "MA27");
#endif
#ifdef HAS_MA86
      supported_hsl_solver = supported_hsl_solver || (linear_solver == "MA86");
#endif
      if (supported_hsl_solver) {
         throw InvalidArgument("The linear solver " + linear_solver + " was requested, but the HSL library is not "
            "functional or does not provide it (with runtime loading, check libhsl_path or the UNO_HSL_LIBRARY environment variable)");
      }
      std::string message = "The linear solver ";
      message.append(linear_solver).append(" is unknown").append("\n").append("The following values are available: ")
            .append(join(SymmetricIndefiniteLinearSolverFactory::available_solvers(), ", "));
      throw InvalidArgument(message);
   }
   } // namespace

   namespace {
      // the available solvers. With HSL runtime loading, the HSL library (of libhsl_path if not empty) is searched for
      // once, and all its solvers are inspected at once
      std::vector<std::string> list_available_solvers([[maybe_unused]] const std::string& libhsl_path) {
         std::vector<std::string> solvers{};
#if defined(HSL_RUNTIME_LOADING)
         // the runtime library may provide only some of the solvers (e.g. MA27 only, from the HSL Archive)
         const HSLAvailability availability = hsl_availability(libhsl_path);
         if (availability.ma57) {
            solvers.emplace_back("MA57");
         }
         if (availability.ma27) {
            solvers.emplace_back("MA27");
         }
#elif defined(HAS_HSL)
         if (linked_hsl_is_functional()) {
            solvers.emplace_back("MA57");
            solvers.emplace_back("MA27");
         }
#else
   #ifdef HAS_MA57
         solvers.emplace_back("MA57");
   #endif
   #ifdef HAS_MA27
         solvers.emplace_back("MA27");
   #endif
#endif

#ifdef HAS_MA86
   #if defined(HSL_RUNTIME_LOADING)
         if (availability.ma86) {
            solvers.emplace_back("MA86");
         }
   #elif defined(HAS_HSL)
         if (linked_hsl_is_functional()) {
            solvers.emplace_back("MA86");
         }
   #else
         solvers.emplace_back("MA86");
   #endif
#endif

#ifdef HAS_MUMPS
         solvers.emplace_back("MUMPS");
#endif

#ifdef HAS_SPRAL
         solvers.emplace_back("SSIDS");
#endif

#ifdef HAS_HIPO
         solvers.emplace_back("HIPO");
#endif

#ifdef HAS_SMF
         solvers.emplace_back("SMF");
#endif
         return solvers;
      }
   } // namespace

   // return the list of available solvers
   std::vector<std::string> SymmetricIndefiniteLinearSolverFactory::available_solvers() {
      return list_available_solvers("");
   }

   std::vector<std::string> SymmetricIndefiniteLinearSolverFactory::available_solvers(const Options& user_options) {
      // with HSL runtime loading, the HSL library of libhsl_path is loaded first: its HSL solvers are then advertised
      return list_available_solvers(user_options.get_string_optional("libhsl_path").value_or(""));
   }

   std::optional<std::string> SymmetricIndefiniteLinearSolverFactory::default_solver(const Options& user_options) {
      const std::vector<std::string> solvers = SymmetricIndefiniteLinearSolverFactory::available_solvers(user_options);
      if (solvers.empty()) {
         return std::nullopt;
      }
      return solvers.front();
   }
} // namespace