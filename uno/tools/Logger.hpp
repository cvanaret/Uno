// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_LOGGER_H
#define UNO_LOGGER_H

#include <string>
#include <iostream>

namespace uno {
   enum Level {
       SILENT = 0, DISCRETE, WARNING, INFO, DEBUG, DEBUG2, DEBUG3
   };

   // The logger has a level and a stream:
   // - the level is that of the current thread (concurrent solves on different threads do not interfere);
   // - the stream is the stream installed on the current thread by a LoggerScope (e.g. the stream of a solver for the
   //   duration of its solve), otherwise the default stream, shared by all threads (std::cout by default).
   // The thread-local state is defined in Logger.cpp and accessed through functions only: a thread_local variable cannot
   // be accessed from another module (DLL) on Windows, and MinGW does not link one accessed from other translation units
   class Logger {
   public:
       // level of the current thread
       [[nodiscard]] static Level level();
       // sets the level of the current thread
       static void set_level(Level level);
       static void set_logger(const std::string& logger_level);
       [[nodiscard]] static Level parse_level(const std::string& logger_level);

       // sets the default stream, shared by all threads
       static void set_stream(std::ostream& output_stream);
       // the stream of the current thread
       [[nodiscard]] static std::ostream& stream();
       static void flush();
   };

   // installs a level and a stream on the current thread for the lifetime of the scope (e.g. that of a solver), then
   // restores the previous ones. A null stream is the default stream, also within the scope of another stream. Scopes
   // can be nested
   class LoggerScope {
   public:
       LoggerScope(Level level, std::ostream* stream);
       ~LoggerScope();
       LoggerScope(const LoggerScope&) = delete;
       LoggerScope& operator=(const LoggerScope&) = delete;

   private:
       const Level previous_level;
       std::ostream* const previous_stream;
   };

   // single overload: const T& binds to const/non-const lvalues and rvalues alike.
   template <typename T>
   const Level& operator<<(const Level& level, const T& element) {
      if (level <= Logger::level()) {
         Logger::stream() << element;
      }
      return level;
   }

   // manipulators (std::endl, std::flush, ...) need the function-pointer overload.
   const Level& operator<<(const Level& level, std::ostream& (*element)(std::ostream&));
} // namespace

#endif // UNO_LOGGER_H
