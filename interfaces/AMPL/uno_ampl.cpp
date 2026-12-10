// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cstdlib>
#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include "AMPLModel.hpp"
#include "optimization/Result.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"
#include "tools/Timer.hpp"
#include "Uno.hpp"

/*
size_t memory_allocation_amount = 0;

void* operator new(size_t size) {
   memory_allocation_amount += size;
   std::cout << "Memory: " << size << '\n';
   return malloc(size);
}
*/

namespace uno {
   void run_uno_ampl(const AMPLModel& model, const Timer& model_read_timer, Options& options) {
      Uno uno{};
      Result result = uno.solve(model, options);
      // the model was read before the solve (not part of the optimization summary)
      result.timers.model_read = model_read_timer;
      DISCRETE << "Model read time:\t\t\t" << result.timers.model_read.get_duration() << "s\n";
      if (options.get_bool("write_solution_to_file")) {
         model.write_solution_to_file(result);
      }
      // std::cout << "memory_allocation_amount = " << memory_allocation_amount << '\n';
   }

   // the user options of the command line (arguments from index "offset" on): the option file first, then the other
   // options of the command line (they take precedence)
   Options read_user_options(int argc, char* argv[], size_t offset) {
      const auto command_line_options = Options::get_command_line_options(argc, argv, offset);
      Options user_options;
      for (const auto& [option_name, option_value]: command_line_options) {
         if (option_name == "option_file") {
            Options::load_option_file(user_options, option_value);
         }
      }
      for (const auto& [option_name, option_value]: command_line_options) {
         if (option_name != "option_file") {
            user_options.set(option_name, option_value);
         }
      }
      return user_options;
   }
} // namespace

int main(int argc, char* argv[]) {
   using namespace uno;

   if (argc == 1 || (argc == 2 && std::string(argv[1]) == "--v")) {
      std::cout << "Uno " << Uno::current_version() << '\n';
   }
   else if (argc == 2 && std::string(argv[1]) == "--dump-options") {
      // Print all available options (type + default value) for automated tools
      Options::dump_default_options();
   }
   else if (argc == 2 && std::string(argv[1]) == "--list-options") {
      // print all the options (name and type), sorted by name, including those without default value
      Options::list_options();
   }
   else if (2 <= argc && std::string(argv[1]) == "--strategies") {
      // ./uno_ampl --strategies [option_name=option_value, ...]: the available linear solvers (and the inequality handling
      // methods that need them) depend on the user options, e.g. the HSL solvers of libhsl_path
      try {
         Uno::print_available_strategies(read_user_options(argc, argv, 2));
      }
      catch (const std::exception& e) {
         std::cout << "uno_ampl failed with the following error: " << e.what() << '\n';
         return EXIT_FAILURE;
      }
   }
   else { // argc >= 2
      // AMPL expects: ./uno_ampl model.nl [-AMPL] [option_name=option_value, ...]
      // the -AMPL flag indicates that the solution should be written to the AMPL solution file
      const bool write_solution_to_file = (argc > 2 && std::string(argv[2]) == "-AMPL");
      const size_t offset = write_solution_to_file ? 3 : 2;
      // the model is read first: with -AMPL, a *.sol file is written even if the options are invalid
      std::unique_ptr<AMPLModel> model{};
      try {
         // create the model
         const char* model_name = argv[1];
         Timer model_read_timer;
         model_read_timer.start();
         model = std::make_unique<AMPLModel>(model_name);
         model_read_timer.stop();

         // user options (they start at index offset)
         Options user_options = read_user_options(argc, argv, offset);
         user_options.set_bool("write_solution_to_file", write_solution_to_file);

         // defaults -> preset -> user options
         Options options;
         DefaultOptions::load(options);
         Logger::set_logger(user_options.get_string_optional("logger").value_or(options.get_string("logger")));

         user_options.print("User options");

         const std::string preset = user_options.get_string_optional("preset").value_or(options.get_string("preset"));
         Presets::set(*model, options, preset, user_options);
         options.overwrite(user_options);

         // solve the model
         run_uno_ampl(*model, model_read_timer, options);
      }
      catch (const std::exception& e) {
         std::cout << "uno_ampl failed with the following error: " << e.what() << '\n';
         // AMPL expects a *.sol file
         if (write_solution_to_file && model != nullptr) {
            try {
               model->write_failure_to_file(e.what());
            }
            catch (const std::exception& write_error) {
               std::cout << "uno_ampl could not write the solution file: " << write_error.what() << '\n';
            }
         }
         return EXIT_FAILURE;
      }
   }
   return EXIT_SUCCESS;
}