// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_INEQUALITYHANDLINGMETHODFACTORY_H
#define UNO_INEQUALITYHANDLINGMETHODFACTORY_H

#include <memory>
#include <vector>
#include "options/Options.hpp"

namespace uno {
   // forward declarations
   class OptimizationProblem;
   class InequalityHandlingMethod;

   class InequalityHandlingMethodFactory {
      public:
         static std::unique_ptr<InequalityHandlingMethod> create(const OptimizationProblem& problem, bool uses_trust_region,
            double objective_multiplier, const Options& options, std::vector<OptionOverride>& option_overrides);

         // the inequality handling methods available with the subproblem solvers of the build and the user options (e.g.
         // the HSL solvers of libhsl_path). Throws if libhsl_path cannot be loaded
         static std::vector<std::string> available_strategies(const Options& user_options);
   };
} // namespace

#endif // UNO_INEQUALITYHANDLINGMETHODFACTORY_H