// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The initial constraint multipliers of an .nl file are in AMPL's conventions, as the multipliers of the .sol file. The
// ASL rescales them in place when the sign convention of the Lagrangian is set (lagscale). The .nl files contain the
// optimal primal-dual point in AMPL's conventions (the multiplier is the derivative of the optimal objective wrt the
// bound of the constraint):
//   initial_dual_min.nl: min  (x - 2)^2  s.t.  x^2 >= 9, x* = 3, y* =  1/3
//   initial_dual_max.nl: max -(x - 2)^2  s.t.  x^2 >= 9, x* = 3, y* = -1/3

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <gtest/gtest.h>
#include "AMPLModel.hpp"
#include "Uno.hpp"
#include "linear_algebra/Vector.hpp"
#include "optimization/Result.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   struct Instance {
      const char* file_name;
      double optimal_multiplier; // AMPL's conventions
   };

   class AMPLInitialDual: public testing::TestWithParam<Instance> {
   protected:
      // solves a model with at most max_iterations iterations, with any available subproblem solver
      static Result solve(const AMPLModel& model, uno_int max_iterations) {
         Options options;
         DefaultOptions::load(options);
         Presets::set(model, options, "auto", Options{});
         options.set_integer("max_iterations", max_iterations);
         Logger::set_level(SILENT);
         Uno uno;
         return uno.solve(model, options);
      }

      [[nodiscard]] static std::string path(const Instance& instance) {
         return std::string(UNO_TEST_DATA_DIRECTORY) + "/" + instance.file_name;
      }
   };
} // namespace

// Uno minimizes sense * f(x) - y c(x): its multiplier of the active constraint c(x) >= l is nonnegative
TEST_P(AMPLInitialDual, InitialMultiplierHasUnoSign) {
   const AMPLModel model(path(this->GetParam()));
   Vector<double> multipliers(model.number_constraints);
   model.initial_dual_point(multipliers);
   EXPECT_DOUBLE_EQ(multipliers[0], 1. / 3.);
}

// without iterations, the initial multiplier is returned unchanged
TEST_P(AMPLInitialDual, InitialMultiplierIsReturnedUnchanged) {
   const AMPLModel model(path(this->GetParam()));
   const Result result = solve(model, 0);
   EXPECT_DOUBLE_EQ(result.constraint_dual_solution[0], this->GetParam().optimal_multiplier);
}

// the multiplier written into the .sol file is in the same conventions as that of the .nl file
TEST_P(AMPLInitialDual, MultiplierOfSolutionFileRoundTrips) {
   // the .sol file is written next to the .nl file: work on a copy. One directory per instance, since the tests may run in
   // parallel (ctest -j) and each one removes its directory
   const std::filesystem::path directory = std::filesystem::path(testing::TempDir()) /
      ("uno_ampl_initial_dual_" + std::filesystem::path(this->GetParam().file_name).stem().string());
   std::filesystem::create_directories(directory);
   const std::filesystem::path nl_file = directory / this->GetParam().file_name;
   std::filesystem::copy_file(path(this->GetParam()), nl_file, std::filesystem::copy_options::overwrite_existing);
   {
      const AMPLModel model(nl_file.string());
      Result result = solve(model, 100);
      ASSERT_EQ(result.optimization_status, OptimizationStatus::SUCCESS);
      model.write_solution_to_file(result);
   }
   std::filesystem::path sol_file = nl_file;
   sol_file.replace_extension(".sol");
   std::ifstream stream(sol_file);
   std::vector<std::string> lines;
   for (std::string line; std::getline(stream, line);) {
      lines.push_back(line);
   }
   stream.close();
   std::filesystem::remove_all(directory);
   // the multiplier and the primal solution are the last two lines before "objno"
   size_t objno = 0;
   while (objno < lines.size() && lines[objno].rfind("objno", 0) != 0) {
      ++objno;
   }
   ASSERT_LT(objno, lines.size());
   ASSERT_GE(objno, size_t{2});
   EXPECT_NEAR(std::stod(lines[objno - 2]), this->GetParam().optimal_multiplier, 1e-6);
   EXPECT_NEAR(std::stod(lines[objno - 1]), 3., 1e-6);
}

INSTANTIATE_TEST_SUITE_P(, AMPLInitialDual,
   testing::Values(Instance{"initial_dual_min.nl", 1. / 3.}, Instance{"initial_dual_max.nl", -1. / 3.}),
   [](const auto& info) { return std::string(info.param.optimal_multiplier > 0. ? "minimize" : "maximize"); });
