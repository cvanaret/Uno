// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_EXCEPTIONS_H
#define UNO_EXCEPTIONS_H

#include <stdexcept>

namespace uno {
   // Uno throws its own exception types instead of std::invalid_argument and std::out_of_range.
   // On macOS, the SDK declares the type_info objects of std::invalid_argument, std::out_of_range and std::length_error
   // as weak symbols: when libuno is loaded into a process that also loads GCC's libstdc++ (e.g. Julia), the dynamic
   // linker binds them to the definitions of libstdc++, whose type_info layout differs from that of libc++abi. Catching
   // such an exception other than by its exact type then crashes (https://github.com/cvanaret/Uno/pull/1146).
   // The type_info of std::logic_error is not weak: these types are safe.

   // an argument (e.g. an option value or a dimension) is not valid
   class InvalidArgument: public std::logic_error {
   public:
      using std::logic_error::logic_error;
   };

   // an index or a key is out of range
   class OutOfRange: public std::logic_error {
   public:
      using std::logic_error::logic_error;
   };
} // namespace

#endif // UNO_EXCEPTIONS_H
