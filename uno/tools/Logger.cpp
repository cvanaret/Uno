// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <stdexcept>
#include "Logger.hpp"

namespace uno {
   thread_local Level Logger::level = INFO;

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
      throw std::out_of_range("The logger level " + logger_level + " was not found");
   }

   void Logger::set_logger(const std::string& logger_level) {
      Logger::level = Logger::parse_level(logger_level);
   }

   void Logger::set_stream(std::ostream& output_stream) {
      Logger::default_stream = &output_stream;
   }

   std::ostream& Logger::stream() {
      return (Logger::scoped_stream != nullptr) ? *Logger::scoped_stream : *Logger::default_stream;
   }

   void Logger::flush() {
      Logger::stream().flush();
   }

   LoggerScope::LoggerScope(Level level, std::ostream* stream): previous_level(Logger::level),
         previous_stream(Logger::scoped_stream) {
      Logger::level = level;
      if (stream != nullptr) {
         Logger::scoped_stream = stream;
      }
   }

   LoggerScope::~LoggerScope() {
      Logger::level = this->previous_level;
      Logger::scoped_stream = this->previous_stream;
   }

   const Level& operator<<(const Level& level, std::ostream& (*element)(std::ostream&)) {
      if (level <= Logger::level) {
         Logger::stream() << element;
      }
      return level;
   }
} // namespace
