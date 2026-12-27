// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_LINKEDHSL_H
#define UNO_LINKEDHSL_H

// libhsl linked at build time (HAS_HSL without HSL_RUNTIME_LOADING).
// The shared libhsl may be hot-swapped (replaced under the same name, without recompiling Uno) with a library that
// provides the HSL routines but not the libHSL extensions LIBHSL_isfunctional and LIBHSL_version (e.g. libcoinhsl).
// Uno therefore does not import these two symbols: they are looked up at runtime in the library that provides the
// HSL routines, and are optional. A static libhsl (HSL_STATIC_LINKING) cannot be swapped: they are called directly.

namespace uno {
   // LIBHSL_isfunctional() if the linked HSL library provides it, true otherwise (the library provides the HSL
   // routines, e.g. libcoinhsl). The library is the one to which the calls of Uno are bound. If it cannot be located,
   // a warning is printed and true is returned
   [[nodiscard]] bool linked_hsl_is_functional();

   // LIBHSL_version() if the linked HSL library provides it. Returns false otherwise (the arguments are not modified)
   [[nodiscard]] bool linked_hsl_version(int& major, int& minor, int& patch);
} // namespace

#endif // UNO_LINKEDHSL_H
