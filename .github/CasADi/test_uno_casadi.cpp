// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Solves HS15 through CasADi's "uno" nlpsol plugin with the filtersqp preset and with the ipopt preset + MUMPS, and
// checks:
// - the status reported by CasADi (success flag and return status);
// - the optimal objective value;
// - the KKT conditions in CasADi's sign conventions (grad f + J^T lam_g + lam_x = 0), which validates the mapping
//   of Uno's multipliers (constraint and bound multipliers) to CasADi's;
// - an iteration callback that requests a stop (termination callback of Uno);
// - optionally (argument --codegen <dir>), the C code generated for the solver, compiled against libuno.
// Prints one Markdown table row per run, and returns a nonzero exit code if a check failed.
//
// usage: test_uno_casadi [--codegen <dir>]

#include <casadi/casadi.hpp>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using namespace casadi;

namespace {
   struct Problem {
      std::string name;
      MX x, p, f, g;
      std::vector<double> x0, lbx, ubx, lbg, ubg, p_value;
      double optimal_objective;
   };

   std::vector<Problem> build_problems() {
      std::vector<Problem> problems;
      const double inf = std::numeric_limits<double>::infinity();
      {
         // Hock-Schittkowski 15 (also solved in the CUTEst workflow)
         MX x = MX::sym("x", 2);
         problems.push_back({"hs015", x, MX(), 100*pow(x(1) - pow(x(0), 2), 2) + pow(1 - x(0), 2),
            vertcat(x(0)*x(1), x(0) + pow(x(1), 2)),
            {-2., 1.}, {-inf, -inf}, {0.5, inf}, {1., 0.}, {inf, inf}, {}, 306.5});
      }
      return problems;
   }

   struct Configuration {
      std::string label;
      Dict uno_options;
   };

   std::vector<Configuration> build_configurations() {
      return {
         {"filtersqp", {{"preset", "filtersqp"}}},
         {"ipopt + MUMPS", {{"preset", "ipopt"}, {"linear_solver", "MUMPS"}}},
      };
   }

   // iteration callback that requests a stop at a given iteration
   class StopAtIteration: public Callback {
   public:
      StopAtIteration(const std::string& name, casadi_int nx, casadi_int ng, casadi_int np, casadi_int stop_iteration):
            nx(nx), ng(ng), np(np), stop_iteration(stop_iteration) {
         construct(name, Dict());
      }
      casadi_int get_n_in() override { return nlpsol_n_out(); }
      casadi_int get_n_out() override { return 1; }
      Sparsity get_sparsity_in(casadi_int i) override {
         const std::string name = nlpsol_out(i);
         if (name == "f") return Sparsity::dense(1);
         if (name == "x" || name == "lam_x") return Sparsity::dense(nx);
         if (name == "g" || name == "lam_g") return Sparsity::dense(ng);
         if (name == "lam_p") return Sparsity::dense(np);
         return Sparsity(0, 0);
      }
      std::vector<DM> eval(const std::vector<DM>& /*arguments*/) const override {
         ++number_calls;
         return {DM(number_calls >= stop_iteration ? 1 : 0)};
      }
      mutable casadi_int number_calls{0};
   private:
      casadi_int nx, ng, np, stop_iteration;
   };

   int number_failures = 0;

   void report(const std::string& problem, const std::string& configuration, const std::string& mode,
         const std::string& status, casadi_int iterations, double objective, double kkt_error, bool passed,
         const std::string& reason) {
      std::cout << "| " << problem << " | " << configuration << " | " << mode << " | " << status << " | " << iterations
         << " | " << objective << " | " << kkt_error << " | " << (passed ? "✅" : "❌ " + reason) << " |\n";
      if (!passed) {
         ++number_failures;
      }
   }

   // KKT error in CasADi's conventions: L = f + lam_g^T g + lam_x^T x
   double kkt_error(const Problem& problem, const DMDict& result) {
      const MX lam_g = MX::sym("lam_g", problem.g.numel());
      MX lagrangian = problem.f;
      if (problem.g.numel() > 0) {
         lagrangian += dot(lam_g, problem.g);
      }
      std::vector<MX> inputs{problem.x, lam_g};
      if (!problem.p.is_empty()) inputs.push_back(problem.p);
      Function lagrangian_gradient("grad_L", inputs, {gradient(lagrangian, problem.x)});
      std::vector<DM> values{result.at("x"), result.at("lam_g")};
      if (!problem.p.is_empty()) values.push_back(DM(problem.p_value));
      const DM stationarity = lagrangian_gradient(values).at(0) + result.at("lam_x");
      return static_cast<double>(norm_inf(stationarity));
   }

   MXDict nlp_of(const Problem& problem) {
      MXDict nlp{{"x", problem.x}, {"f", problem.f}};
      if (problem.g.numel() > 0) nlp["g"] = problem.g;
      if (!problem.p.is_empty()) nlp["p"] = problem.p;
      return nlp;
   }

   DMDict arguments_of(const Problem& problem) {
      DMDict arguments{{"x0", problem.x0}, {"lbx", problem.lbx}, {"ubx", problem.ubx}};
      if (problem.g.numel() > 0) {
         arguments["lbg"] = problem.lbg;
         arguments["ubg"] = problem.ubg;
      }
      if (!problem.p.is_empty()) arguments["p"] = problem.p_value;
      return arguments;
   }

   void check(const Problem& problem, const Configuration& configuration, const std::string& mode,
         const DMDict& result, const Dict& stats) {
      const double objective = static_cast<double>(result.at("f"));
      const double error = kkt_error(problem, result);
      const bool success = stats.count("success") ? stats.at("success").as_bool() : false;
      const std::string status = stats.count("return_status") ? stats.at("return_status").to_string() : "-";
      const casadi_int iterations = stats.count("iter_count") ? stats.at("iter_count").to_int() : -1;
      std::string reason;
      if (!success) {
         reason = "not solved";
      }
      else if (std::abs(objective - problem.optimal_objective) > 1e-5 * std::max(1., std::abs(problem.optimal_objective))) {
         reason = "wrong objective";
      }
      else if (error > 1e-5) {
         reason = "KKT conditions violated";
      }
      report(problem.name, configuration.label, mode, status, iterations, objective, error, reason.empty(), reason);
   }

   void solve(const Problem& problem, const Configuration& configuration) {
      try {
         Dict options{{"uno", configuration.uno_options}, {"print_time", false}};
         Function solver = nlpsol("solver", "uno", nlp_of(problem), options);
         const DMDict result = solver(arguments_of(problem));
         check(problem, configuration, "C++", result, solver.stats());
      }
      catch (const std::exception& exception) {
         report(problem.name, configuration.label, "C++", "exception", -1, NAN, NAN, false, exception.what());
      }
   }

   // generates the C code of the solver, compiles it against libuno, and solves the problem with the compiled code
   void solve_codegen(const Problem& problem, const Configuration& configuration, const std::string& directory) {
      try {
         Dict options{{"uno", configuration.uno_options}, {"print_time", false}};
         Function solver = nlpsol("solver", "uno", nlp_of(problem), options);
         std::string base_name = problem.name + "_" + configuration.uno_options.at("preset").to_string();
         if (configuration.uno_options.count("hessian_model")) base_name += "_lbfgs";
         const std::string c_file = directory + "/" + base_name + ".c";
         const std::string library = directory + "/" + base_name + ".so";
         CodeGenerator generator(base_name + ".c", {{"with_header", false}});
         generator.add(solver);
         generator.generate(directory + "/");
         const std::string compile = "gcc -std=c99 -O1 -fPIC -shared " + c_file + " -I/usr/local/include/uno"
            " -L/usr/local/lib -luno -lm -o " + library;
         casadi_assert(std::system(compile.c_str()) == 0, "Cannot compile " + c_file);
         Function compiled_solver = external("solver", library);
         const DMDict result = compiled_solver(arguments_of(problem));
         // the generated code returns no stats: reuse the success check of check() with a fake success flag, and
         // compare the result against the result of the C++ solver
         Dict stats{{"success", true}, {"return_status", "compiled"}, {"iter_count", -1}};
         check(problem, configuration, "codegen", result, stats);
      }
      catch (const std::exception& exception) {
         report(problem.name, configuration.label, "codegen", "exception", -1, NAN, NAN, false, exception.what());
      }
   }

   void solve_with_stopping_callback(const Problem& problem) {
      const casadi_int stop_iteration = 3;
      try {
         StopAtIteration callback("stop_at_iteration", problem.x.numel(), problem.g.numel(), problem.p.numel(),
            stop_iteration);
         Dict options{{"uno", Dict{{"preset", "ipopt"}, {"linear_solver", "MUMPS"}}}, {"print_time", false},
            {"iteration_callback", callback}};
         Function solver = nlpsol("solver", "uno", nlp_of(problem), options);
         solver(arguments_of(problem));
         const Dict stats = solver.stats();
         const std::string status = stats.at("return_status").to_string();
         const casadi_int iterations = stats.at("iter_count").to_int();
         const bool passed = (status == "User requested stop" && callback.number_calls == stop_iteration);
         report(problem.name, "ipopt + MUMPS", "stopping callback", status, iterations, NAN, NAN, passed,
            "callback called " + std::to_string(callback.number_calls) + " times");
      }
      catch (const std::exception& exception) {
         report(problem.name, "ipopt + MUMPS", "stopping callback", "exception", -1, NAN, NAN, false, exception.what());
      }
   }
} // namespace

int main(int argc, char* argv[]) {
   std::string codegen_directory;
   for (int i = 1; i < argc; ++i) {
      if (std::string(argv[i]) == "--codegen" && i + 1 < argc) {
         codegen_directory = argv[++i];
      }
   }

   std::cout << "| Problem | Configuration | Mode | Return status | Iterations | Objective | KKT error | Result |\n";
   std::cout << "| :--- | :--- | :--- | :--- | ---: | ---: | ---: | :--- |\n";
   const std::vector<Problem> problems = build_problems();
   for (const Problem& problem: problems) {
      for (const Configuration& configuration: build_configurations()) {
         solve(problem, configuration);
         if (!codegen_directory.empty()) {
            solve_codegen(problem, configuration, codegen_directory);
         }
      }
   }
   solve_with_stopping_callback(problems[0]);
   std::cout << "\n" << number_failures << " failure(s)\n";
   return (number_failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
