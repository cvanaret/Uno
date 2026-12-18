// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <string>
#include <stdexcept>
#include "GlobalizationMechanismFactory.hpp"
#include "ingredients/globalization_mechanisms/TrustRegionStrategy.hpp"
#include "ingredients/globalization_mechanisms/BacktrackingLineSearch.hpp"
#include "options/Options.hpp"
#include "tools/Exceptions.hpp"

namespace uno {
   std::unique_ptr<GlobalizationMechanism> GlobalizationMechanismFactory::create(const Model& model, const Options& options,
         std::vector<OptionOverride>& option_overrides) {
      const std::string& mechanism_type = options.get_string("globalization_mechanism");
       if (mechanism_type == "TR") {
           return std::make_unique<TrustRegionStrategy>(model, options, option_overrides);
       }
       else if (mechanism_type == "LS") {
           return std::make_unique<BacktrackingLineSearch>(model, options, option_overrides);
       }
       throw InvalidArgument("GlobalizationMechanism " + mechanism_type + " is not supported");
   }
} // namespace