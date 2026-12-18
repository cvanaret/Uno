// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <stdexcept>
#include "LPSolverFactory.hpp"
#include "LPSolver.hpp"
#include "linear_algebra/Vector.hpp"
#include "options/Options.hpp"
#include "tools/Exceptions.hpp"

#ifdef HAS_BQPD
#include "ingredients/subproblem_solvers/BQPD/BQPDSolver.hpp"
#endif
#ifdef HAS_HIGHS
#include "ingredients/subproblem_solvers/HiGHS/HiGHSSolver.hpp"
#endif

namespace uno {
   std::unique_ptr<LPSolver> LPSolverFactory::create([[maybe_unused]] const Options& options) {
      try {
         [[maybe_unused]] const std::string& LP_solver_name = options.get_string("LP_solver");
#ifdef HAS_BQPD
         if (LP_solver_name == "BQPD") {
            return std::make_unique<BQPDSolver>(options);
         }
#endif
#ifdef HAS_HIGHS
         // two possible cases
         if (LP_solver_name == "HIGHS" || LP_solver_name == "HiGHS") {
            return std::make_unique<HiGHSSolver>(options);
         }
#endif
         std::string message = "The LP solver ";
         message.append(LP_solver_name).append(" is unknown").append("\n").append("The following values are available: ")
               .append(join(LPSolverFactory::available_solvers, ", "));
         throw InvalidArgument(message);
      }
      catch (const OutOfRange& exception) {
         std::string message = exception.what();
         message.append("\n").append("The following values are available: ").append(join(LPSolverFactory::available_solvers, ", "));
         throw OutOfRange(message);
      }
   }
} // namespace