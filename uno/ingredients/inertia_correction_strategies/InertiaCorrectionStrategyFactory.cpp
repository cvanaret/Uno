// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <stdexcept>
#include <string>
#include "InertiaCorrectionStrategyFactory.hpp"
#include "PrimalInertiaCorrection.hpp"
#include "PrimalDualInertiaCorrection.hpp"
#include "NoInertiaCorrection.hpp"
#include "options/Options.hpp"
#include "tools/Exceptions.hpp"

namespace uno {
   std::unique_ptr<InertiaCorrectionStrategy> InertiaCorrectionStrategyFactory::create(const Options& options) {
      const std::string& strategy_name = options.get_string("inertia_correction_strategy");
      if (strategy_name == "primal") {
         return std::make_unique<PrimalInertiaCorrection>(options);
      }
      else if (strategy_name == "primal_dual") {
         return std::make_unique<PrimalDualInertiaCorrection>(options);
      }
      else if (strategy_name == "none") {
         return std::make_unique<NoInertiaCorrection>();
      }
      throw InvalidArgument("Inertia correction strategy " + strategy_name + " does not exist");
   }
} // namespace