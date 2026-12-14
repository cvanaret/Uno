// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Tests of the logger of the C API: each solver can have its own logger stream (uno_set_solver_logger_stream_callback),
// and the default logger stream is shared by the solvers without their own stream

#include <gtest/gtest.h>
#include <ostream>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>
#include "CAPITestProblem.hpp"
#include "tools/Logger.hpp"

using namespace uno;
using namespace uno::capi_test;

static_assert(noexcept(uno_set_solver_logger_stream_callback(nullptr, nullptr, nullptr)));
static_assert(noexcept(uno_reset_solver_logger_stream(nullptr)));
// the logger functions return a status code (UNO_STATUS_SUCCESS upon success)
static_assert(std::is_same_v<decltype(uno_set_solver_logger_stream_callback(nullptr, nullptr, nullptr)), uno_int>);
static_assert(std::is_same_v<decltype(uno_reset_solver_logger_stream(nullptr)), uno_int>);
static_assert(std::is_same_v<decltype(uno_set_logger_stream_callback(nullptr, nullptr)), uno_int>);
static_assert(std::is_same_v<decltype(uno_reset_logger_stream()), uno_int>);

namespace {
   // appends the messages of the logger to a string
   uno_int append_to_string(const char* buffer, uno_int length, void* user_data) {
      static_cast<std::string*>(user_data)->append(buffer, static_cast<size_t>(length));
      return length;
   }

   size_t count_occurrences(const std::string& text, const std::string& pattern) {
      size_t count = 0;
      for (size_t position = text.find(pattern); position != std::string::npos; position = text.find(pattern, position + 1)) {
         ++count;
      }
      return count;
   }

   // the end of the output of an optimization
   const std::string optimization_summary{"Optimization status"};

   // a configuration whose subproblem solvers are thread-safe: SLP with HiGHS. BQPD (common blocks) and MUMPS (module
   // variables) have global state, and cannot be used by concurrent solves
   constexpr bool has_thread_safe_configuration() {
#if defined(HAS_HIGHS)
      return true;
#else
      return false;
#endif
   }

   // a solver with the INFO logger level, and an hs015 model
   class LoggedSolve {
   public:
      explicit LoggedSolve(const char* preset = available_preset()): model(create_hs015_model()), solver(new_solver()) {
         EXPECT_NE(this->model, nullptr);
         EXPECT_NE(this->solver, nullptr);
         EXPECT_EQ(uno_set_solver_preset(this->solver, preset), UNO_STATUS_SUCCESS);
         EXPECT_EQ(uno_set_solver_string_option(this->solver, "logger", "INFO"), UNO_STATUS_SUCCESS);
      }
      ~LoggedSolve() {
         uno_destroy_solver(this->solver);
         uno_destroy_model(this->model);
      }
      LoggedSolve(const LoggedSolve&) = delete;
      LoggedSolve& operator=(const LoggedSolve&) = delete;

      void optimize() const {
         EXPECT_EQ(uno_optimize(this->solver, this->model), UNO_STATUS_SUCCESS);
      }

      uno_model* const model;
      uno_solver* const solver;
   };

   // captures the default logger stream for the lifetime of the object
   class DefaultStreamCapture {
   public:
      DefaultStreamCapture() {
         EXPECT_EQ(uno_set_logger_stream_callback(append_to_string, &this->output), UNO_STATUS_SUCCESS);
      }
      ~DefaultStreamCapture() {
         EXPECT_EQ(uno_reset_logger_stream(), UNO_STATUS_SUCCESS);
      }
      DefaultStreamCapture(const DefaultStreamCapture&) = delete;
      DefaultStreamCapture& operator=(const DefaultStreamCapture&) = delete;

      std::string output{};
   };
} // namespace

// the logger tests solve models (skipped without subproblem solver), and restore the logger level of the thread
class CAPILogger: public testing::Test {
protected:
   void SetUp() override {
      if (available_preset() == nullptr) {
         GTEST_SKIP() << "no subproblem solver available";
      }
   }

   void TearDown() override {
      Logger::set_level(this->level);
   }

private:
   const Level level{Logger::level()};
};

TEST_F(CAPILogger, InvalidArgumentsAreRejected) {
   std::string output{};
   EXPECT_EQ(uno_set_solver_logger_stream_callback(nullptr, append_to_string, &output), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_reset_solver_logger_stream(nullptr), UNO_STATUS_INVALID_ARGUMENT);
   uno_solver* solver = new_solver();
   ASSERT_NE(solver, nullptr);
   EXPECT_EQ(uno_set_solver_logger_stream_callback(solver, nullptr, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_reset_solver_logger_stream(solver), UNO_STATUS_SUCCESS);
   uno_destroy_solver(solver);
}

namespace {
   // writes nothing the first time it is called (short count), then appends the messages to a string
   struct ShortWriteLogger {
      std::string output{};
      bool first_call{true};
   };

   uno_int write_nothing_first(const char* buffer, uno_int length, void* user_data) {
      auto* logger = static_cast<ShortWriteLogger*>(user_data);
      if (logger->first_call) {
         logger->first_call = false;
         return 0;
      }
      logger->output.append(buffer, static_cast<size_t>(length));
      return length;
   }
} // namespace

// a callback that writes less than it is given loses that output, but the stream remains usable: the output of the
// following solves is received
TEST_F(CAPILogger, ShortWriteDoesNotSilenceTheStream) {
   const LoggedSolve solve;
   ShortWriteLogger logger{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, write_nothing_first, &logger), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_FALSE(logger.first_call);
   EXPECT_EQ(count_occurrences(logger.output, optimization_summary), 1) << logger.output;
   solve.optimize();
   EXPECT_EQ(count_occurrences(logger.output, optimization_summary), 2) << logger.output;
}

// the output of a solve goes to the stream of its solver, not to the default stream
TEST_F(CAPILogger, SolverStreamReceivesTheOutputOfItsSolve) {
   DefaultStreamCapture default_stream;
   const LoggedSolve solve;
   std::string output{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_EQ(count_occurrences(output, optimization_summary), 1) << output;
   EXPECT_EQ(default_stream.output, "");
}

// the warnings of the option and result functions of a solver go to its stream
TEST_F(CAPILogger, SolverStreamReceivesTheWarningsOfItsFunctions) {
   Logger::set_level(WARNING);
   DefaultStreamCapture default_stream;
   const LoggedSolve solve;
   std::string output{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_integer_option(solve.solver, "not_an_option", 1), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_get_solution_objective(solve.solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_NE(output.find("not_an_option"), std::string::npos) << output;
   EXPECT_NE(output.find("valid pointer"), std::string::npos) << output;
   EXPECT_EQ(default_stream.output, "");
}

// two solvers with their own streams: no output goes to the other stream
TEST_F(CAPILogger, SolversHaveTheirOwnStreams) {
   DefaultStreamCapture default_stream;
   const LoggedSolve first_solve, second_solve;
   std::string first_output{}, second_output{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(first_solve.solver, append_to_string, &first_output), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_logger_stream_callback(second_solve.solver, append_to_string, &second_output), UNO_STATUS_SUCCESS);
   first_solve.optimize();
   EXPECT_EQ(count_occurrences(first_output, optimization_summary), 1);
   EXPECT_EQ(second_output, "");
   second_solve.optimize();
   EXPECT_EQ(count_occurrences(first_output, optimization_summary), 1);
   EXPECT_EQ(count_occurrences(second_output, optimization_summary), 1);
   EXPECT_EQ(default_stream.output, "");
}

// without its own stream (or after a reset), a solver writes to the default stream
TEST_F(CAPILogger, SolverWithoutStreamUsesTheDefaultStream) {
   DefaultStreamCapture default_stream;
   const LoggedSolve solve;
   std::string output{};
   solve.optimize();
   EXPECT_EQ(count_occurrences(default_stream.output, optimization_summary), 1);
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_reset_solver_logger_stream(solve.solver), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_EQ(count_occurrences(default_stream.output, optimization_summary), 2);
   EXPECT_EQ(output, "");
}

// destroying a solver with its own stream does not leave a dangling stream on the thread
TEST_F(CAPILogger, DestroyedSolverLeavesNoDanglingStream) {
   const std::ostream* const previous_stream = &Logger::stream();
   std::string output{};
   uno_solver* solver = new_solver();
   ASSERT_NE(solver, nullptr);
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   uno_destroy_solver(solver);
   EXPECT_EQ(&Logger::stream(), previous_stream);
}

// setting the stream of a solver does not change the stream of the thread, and the stream of the thread is restored
// after the optimization
TEST_F(CAPILogger, SolveStreamIsRestored) {
   const std::ostream* const previous_stream = &Logger::stream();
   const LoggedSolve solve;
   std::string output{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   EXPECT_EQ(&Logger::stream(), previous_stream);
   solve.optimize();
   EXPECT_EQ(&Logger::stream(), previous_stream);
   EXPECT_EQ(count_occurrences(output, optimization_summary), 1) << output;
}

// the logger level set by the options of a solve does not outlive the solve
TEST_F(CAPILogger, SolveLevelIsRestored) {
   Logger::set_level(WARNING);
   {
      const LoggedSolve solve;
      std::string output{};
      ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
      ASSERT_EQ(uno_set_solver_string_option(solve.solver, "logger", "DEBUG"), UNO_STATUS_SUCCESS);
      solve.optimize();
      EXPECT_EQ(Logger::level(), WARNING);
   }
}

// solves on different threads, each with its own stream: each stream receives the output of its solve only
TEST_F(CAPILogger, ConcurrentSolvesDoNotInterfere) {
   if (!has_thread_safe_configuration()) {
      GTEST_SKIP() << "no thread-safe subproblem solver";
   }
   DefaultStreamCapture default_stream;
   constexpr size_t number_threads = 4;
   constexpr size_t number_solves = 3;
   std::vector<std::string> outputs(number_threads);
   std::vector<std::thread> threads;
   for (size_t thread_index = 0; thread_index < number_threads; ++thread_index) {
      threads.emplace_back([&outputs, thread_index]() {
         const LoggedSolve solve("filterslp");
         EXPECT_EQ(uno_set_solver_string_option(solve.solver, "LP_solver", "HiGHS"), UNO_STATUS_SUCCESS);
         EXPECT_EQ(uno_set_solver_string_option(solve.solver, "QP_solver", "HiGHS"), UNO_STATUS_SUCCESS);
         if (uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &outputs[thread_index]) ==
               UNO_STATUS_SUCCESS) {
            for (size_t solve_index = 0; solve_index < number_solves; ++solve_index) {
               solve.optimize();
            }
         }
      });
   }
   for (std::thread& thread: threads) {
      thread.join();
   }
   for (const std::string& output: outputs) {
      EXPECT_EQ(count_occurrences(output, optimization_summary), number_solves) << output;
   }
   EXPECT_EQ(default_stream.output, "");
}

namespace {
   struct ReentrantLogger {
      std::string output{};
      size_t calls{0};
   };

   // writes to the logger again (an error of the C API is reported to the current logger stream: this one)
   uno_int reentrant_logger(const char* buffer, uno_int length, void* user_data) {
      auto* logger = static_cast<ReentrantLogger*>(user_data);
      logger->output.append(buffer, static_cast<size_t>(length));
      if (logger->calls++ == 0) {
         double objective{};
         uno_get_solution_objective(nullptr, &objective); // "Please specify a valid solver."
      }
      return length;
   }
} // namespace

// a logger callback that writes to the logger again: the output was flushed twice and the buffer was corrupted
TEST_F(CAPILogger, ReentrantLoggerCallback) {
   const LoggedSolve solve;
   ReentrantLogger logger;
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, reentrant_logger, &logger), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_EQ(count_occurrences(logger.output, optimization_summary), 1);
   EXPECT_EQ(count_occurrences(logger.output, "Please specify a valid solver."), 1) << logger.output;
}

// same with the default logger stream
TEST_F(CAPILogger, ReentrantDefaultLoggerCallback) {
   const LoggedSolve solve;
   ReentrantLogger logger;
   ASSERT_EQ(uno_set_logger_stream_callback(reentrant_logger, &logger), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_EQ(uno_reset_logger_stream(), UNO_STATUS_SUCCESS);
   EXPECT_EQ(count_occurrences(logger.output, optimization_summary), 1);
   EXPECT_EQ(count_occurrences(logger.output, "Please specify a valid solver."), 1) << logger.output;
}

namespace {
   struct NestedSolverLogger {
      std::string output{};
      size_t calls{0};
   };

   // uses, during the first call, another solver without stream and a model function
   uno_int nested_solver_logger(const char* buffer, uno_int length, void* user_data) {
      auto* logger = static_cast<NestedSolverLogger*>(user_data);
      logger->output.append(buffer, static_cast<size_t>(length));
      if (logger->calls++ == 0) {
         uno_solver* other_solver = new_solver();
         uno_set_solver_integer_option(other_solver, "option_of_the_other_solver", 1);
         uno_destroy_solver(other_solver);
         uno_set_objective(nullptr, UNO_MINIMIZE, nullptr, nullptr); // "Please specify a valid model."
      }
      return length;
   }
} // namespace

// a solver without its own stream writes to the default stream, even when it is used while another solver writes to
// its stream (here, from its logger callback). Functions that are not those of a solver (e.g. the model functions)
// write to the current stream
TEST_F(CAPILogger, SolverWithoutStreamUsesTheDefaultStreamWithinAnotherSolver) {
   Logger::set_level(WARNING);
   DefaultStreamCapture default_stream;
   const LoggedSolve solve;
   NestedSolverLogger logger;
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, nested_solver_logger, &logger), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_EQ(count_occurrences(logger.output, optimization_summary), 1);
   EXPECT_EQ(count_occurrences(logger.output, "option_of_the_other_solver"), 0) << logger.output;
   EXPECT_EQ(count_occurrences(logger.output, "Please specify a valid model."), 1) << logger.output;
   EXPECT_EQ(count_occurrences(default_stream.output, "option_of_the_other_solver"), 1) << default_stream.output;
}

// all the warnings of the functions that take a solver as argument go to its stream, including those about the other
// arguments
TEST_F(CAPILogger, AllWarningsOfTheSolverFunctionsGoToItsStream) {
   Logger::set_level(WARNING);
   DefaultStreamCapture default_stream;
   const LoggedSolve solve;
   std::string output{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_string_option(solve.solver, "logger", nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_integer_option(solve.solver, nullptr, 1), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_preset(solve.solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_load_solver_option_file(solve.solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   ASSERT_TRUE(uno_set_solver_string_option(solve.solver, "logger", "SILENT") == UNO_STATUS_SUCCESS);
   solve.optimize();
   double value{};
   EXPECT_EQ(uno_get_primal_solution_component(solve.solver, 1000, &value), UNO_STATUS_INVALID_INDEX);
   uno_int number_variables{0};
   EXPECT_EQ(uno_get_solution_number_variables(solve.solver, &number_variables), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_primal_solution(solve.solver, number_variables, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   for (const char* message: {"valid option value", "valid option name", "valid preset", "valid option file name",
         "The index is not valid", "valid pointer to the values"}) {
      EXPECT_EQ(count_occurrences(output, message), 1) << message << "\n" << output;
   }
   EXPECT_EQ(default_stream.output, "");
}

namespace {
   // tries to replace the logger stream and the callbacks of the solver, and to start another optimization with it,
   // during its optimization
   struct Replacement {
      uno_solver* solver{nullptr};
      uno_model* model{nullptr};
      std::string other_output{};
      size_t calls{0};
      uno_int set_stream{UNO_STATUS_SUCCESS};
      uno_int reset_stream{UNO_STATUS_SUCCESS};
      uno_int set_callbacks{UNO_STATUS_SUCCESS};
      uno_int optimize{UNO_STATUS_SUCCESS};
   };

   uno_int replace_during_optimization(const uno_iterate* /*iterate*/, void* user_data) {
      auto* replacement = static_cast<Replacement*>(user_data);
      if (replacement->calls++ == 0) {
         replacement->set_stream = uno_set_solver_logger_stream_callback(replacement->solver, append_to_string,
            &replacement->other_output);
         replacement->reset_stream = uno_reset_solver_logger_stream(replacement->solver);
         replacement->set_callbacks = uno_set_solver_callbacks(replacement->solver, nullptr, nullptr, nullptr);
         replacement->optimize = uno_optimize(replacement->solver, replacement->model);
      }
      return 0;
   }
} // namespace

// the stream and the callbacks of a solver cannot be replaced during its optimization (from a callback): the stream
// in use would be destroyed
TEST_F(CAPILogger, StreamAndCallbacksCannotBeReplacedDuringTheOptimization) {
   const LoggedSolve solve;
   std::string output{};
   ASSERT_EQ(uno_set_solver_logger_stream_callback(solve.solver, append_to_string, &output), UNO_STATUS_SUCCESS);
   Replacement replacement{solve.solver, solve.model};
   ASSERT_EQ(uno_set_solver_callbacks(solve.solver, nullptr, replace_during_optimization, &replacement), UNO_STATUS_SUCCESS);
   solve.optimize();
   EXPECT_GT(replacement.calls, 1u);
   EXPECT_EQ(replacement.set_stream, UNO_STATUS_BUSY);
   EXPECT_EQ(replacement.reset_stream, UNO_STATUS_BUSY);
   EXPECT_EQ(replacement.set_callbacks, UNO_STATUS_BUSY);
   EXPECT_EQ(replacement.optimize, UNO_STATUS_BUSY);
   EXPECT_EQ(count_occurrences(output, optimization_summary), 1) << output;
   EXPECT_EQ(replacement.other_output, "");
   // after the optimization, they can be replaced
   EXPECT_EQ(uno_reset_solver_logger_stream(solve.solver), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_callbacks(solve.solver, nullptr, nullptr, nullptr), UNO_STATUS_SUCCESS);
}
