// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <stdexcept>
#include "Logger.hpp"
#include "tools/Exceptions.hpp"

namespace uno {
   namespace {
      // level of the current thread
      thread_local Level current_level = INFO;
      // stream installed on the current thread by a LoggerScope (nullptr: the default stream)
      thread_local std::ostream* scoped_stream = nullptr;
      // default stream, shared by all threads
      std::ostream* default_stream = &std::cout;
   } // namespace

   Level Logger::level() {
      return current_level;
   }

   void Logger::set_level(Level level) {
      current_level = level;
   }

   Level Logger::parse_level(const std::string& logger_level) {
      if (logger_level == "SILENT") {
         return SILENT;
      }
      else if (logger_level == "DISCRETE") {
         return DISCRETE;
      }
      else if (logger_level == "WARNING") {
         return WARNING;
      }
      else if (logger_level == "INFO") {
         return INFO;
      }
      else if (logger_level == "DEBUG") {
         return DEBUG;
      }
      else if (logger_level == "DEBUG2") {
         return DEBUG2;
      }
      else if (logger_level == "DEBUG3") {
         return DEBUG3;
      }
      throw OutOfRange("The logger level " + logger_level + " was not found");
   }

   void Logger::set_logger(const std::string& logger_level) {
      current_level = Logger::parse_level(logger_level);
   }

   void Logger::set_stream(std::ostream& output_stream) {
      default_stream = &output_stream;
   }

   std::ostream& Logger::stream() {
      return (scoped_stream != nullptr) ? *scoped_stream : *default_stream;
   }

   void Logger::flush() {
      Logger::stream().flush();
   }

   LoggerScope::LoggerScope(Level level, std::ostream* stream): previous_level(current_level),
         previous_stream(scoped_stream) {
      current_level = level;
      scoped_stream = stream;
   }

   LoggerScope::~LoggerScope() {
      current_level = this->previous_level;
      scoped_stream = this->previous_stream;
   }

   const Level& operator<<(const Level& level, std::ostream& (*element)(std::ostream&)) {
      if (level <= current_level) {
         Logger::stream() << element;
      }
      return level;
   }
} // namespace
