// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cctype>
#include "Strings.hpp"

namespace uno {
   std::string abbreviate(std::string_view string) {
      constexpr size_t max_printed_length = 64;
      if (string.size() <= max_printed_length) {
         return std::string(string);
      }
      // do not cut a UTF-8 character: skip back over its continuation bytes (10xxxxxx)
      size_t length = max_printed_length;
      while (0 < length && (static_cast<unsigned char>(string[length]) & 0xC0) == 0x80) {
         --length;
      }
      return std::string(string.substr(0, length)) + "... (" + std::to_string(string.size()) + " characters)";
   }
} // namespace
