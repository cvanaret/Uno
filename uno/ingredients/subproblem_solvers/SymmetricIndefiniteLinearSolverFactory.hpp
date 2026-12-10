// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_LINEARSOLVERFACTORY_H
#define UNO_LINEARSOLVERFACTORY_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace uno {
   // forward declaration
   template <class ElementType>
   class DirectSymmetricIndefiniteLinearSolver;
   class Options;

   class SymmetricIndefiniteLinearSolverFactory {
   public:
      // libhsl_path: runtime HSL library name for MA27/MA57 (empty = platform default libhsl.<ext>)
      // allow_scaling: attach the linear system scaling strategy (option linear_system_scaling). Solvers that only compute
      // inertias do not need it (a positive diagonal scaling preserves the inertia)
      static std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> create(const Options& options, bool allow_scaling = true);

      // return the list of available solvers. With HSL runtime loading, the HSL solvers are those of the library loaded
      // so far, otherwise of the default library (UNO_HSL_LIBRARY or the platform default), which is probed
      static std::vector<std::string> available_solvers();

      // return the list of solvers available with the user options: the HSL library of libhsl_path (if any) is loaded
      // first, as when a linear solver is created. Throws if libhsl_path cannot be loaded
      static std::vector<std::string> available_solvers(const Options& user_options);

      // the linear solver used when the option linear_solver is not set: the first solver available with the user
      // options (the HSL solvers come first). nullopt if no linear solver is available. Throws if libhsl_path cannot be
      // loaded
      static std::optional<std::string> default_solver(const Options& user_options);
   };
} // namespace

#endif // UNO_LINEARSOLVERFACTORY_H
