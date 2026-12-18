// Copyright (c) 2026 Joris Gillis, Alexis Montoison and Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "HSLLoader.hpp"
#include <cstddef>
#include <mutex>
#include <stdexcept>
#include "tools/DynamicLoader.hpp"
#include "tools/Logger.hpp"
#include "tools/Exceptions.hpp"

// default library name: libhsl.<platform shared-lib extension>
#if defined(_WIN32)
#define UNO_HSL_DEFAULT_LIBRARY "libhsl.dll"
#elif defined(__APPLE__)
#define UNO_HSL_DEFAULT_LIBRARY "libhsl.dylib"
#else
#define UNO_HSL_DEFAULT_LIBRARY "libhsl.so"
#endif

namespace uno {
   LIBHSL_version_fp hsl_libhsl_version = nullptr;
   ma57id_fp hsl_ma57id = nullptr;
   ma57ad_fp hsl_ma57ad = nullptr;
   ma57bd_fp hsl_ma57bd = nullptr;
   ma57cd_fp hsl_ma57cd = nullptr;
   ma57dd_fp hsl_ma57dd = nullptr;
   ma57ed_fp hsl_ma57ed = nullptr;
   ma27id_fp hsl_ma27id = nullptr;
   ma27ad_fp hsl_ma27ad = nullptr;
   ma27bd_fp hsl_ma27bd = nullptr;
   ma27cd_fp hsl_ma27cd = nullptr;
   ma86_default_control_fp hsl_ma86_default_control = nullptr;
   ma86_analyse_fp hsl_ma86_analyse = nullptr;
   ma86_factor_fp hsl_ma86_factor = nullptr;
   ma86_solve_fp hsl_ma86_solve = nullptr;
   ma86_finalise_fp hsl_ma86_finalise = nullptr;
   mc68_default_control_fp hsl_mc68_default_control = nullptr;
   mc68_order_fp hsl_mc68_order = nullptr;

   namespace {
      LibraryHandle hsl_handle = nullptr;
      std::string hsl_loaded_name{}; // the library name that was actually dlopen'd (for the mismatch warning)
      bool hsl_loaded_explicitly{false}; // loaded with an explicit library name (libhsl_path), not by a probe
      size_t hsl_number_users{0}; // number of live HSL solvers (HSLLibraryUse): the library cannot be replaced while in use
      // the loader is shared by all the solvers (possibly on several threads). It protects the handle, the function
      // pointers and the number of users
      std::mutex hsl_mutex;

      void resolve_symbols() {
         resolve(hsl_handle, hsl_libhsl_version, "LIBHSL_version");
         resolve(hsl_handle, hsl_ma57id, "ma57id");
         resolve(hsl_handle, hsl_ma57ad, "ma57ad");
         resolve(hsl_handle, hsl_ma57bd, "ma57bd");
         resolve(hsl_handle, hsl_ma57cd, "ma57cd");
         resolve(hsl_handle, hsl_ma57dd, "ma57dd");
         resolve(hsl_handle, hsl_ma57ed, "ma57ed");
         resolve(hsl_handle, hsl_ma27id, "ma27id");
         resolve(hsl_handle, hsl_ma27ad, "ma27ad");
         resolve(hsl_handle, hsl_ma27bd, "ma27bd");
         resolve(hsl_handle, hsl_ma27cd, "ma27cd");
         resolve(hsl_handle, hsl_ma86_default_control, "ma86_default_control_d");
         resolve(hsl_handle, hsl_ma86_analyse, "ma86_analyse_d");
         resolve(hsl_handle, hsl_ma86_factor, "ma86_factor_d");
         resolve(hsl_handle, hsl_ma86_solve, "ma86_solve_d");
         resolve(hsl_handle, hsl_ma86_finalise, "ma86_finalise_d");
         resolve(hsl_handle, hsl_mc68_default_control, "mc68_default_control_i");
         resolve(hsl_handle, hsl_mc68_order, "mc68_order_i");
      }

      // precondition: hsl_mutex is locked
      bool load_hsl_library_locked(const std::string& user_library_name) {
         // resolve the effective library name (explicit request > UNO_HSL_LIBRARY env > platform default),
         // done unconditionally so we can compare it against an already-loaded library below.
         const std::string name = resolve_library_name(user_library_name, "UNO_HSL_LIBRARY", UNO_HSL_DEFAULT_LIBRARY);
         const bool explicit_request = !user_library_name.empty();

         // cache success only: a failed probe (e.g. the early available_solvers() check with no name) must not block a
         // later load with an explicit libhsl_path.
         if (hsl_handle != nullptr) {
            if (!explicit_request || name == hsl_loaded_name) {
               hsl_loaded_explicitly = hsl_loaded_explicitly || explicit_request;
               return true;
            }
            // an explicit request for another library is never silently ignored. Another explicit library cannot be
            // replaced (HSL solvers may use it)
            if (hsl_loaded_explicitly) {
               throw InvalidArgument("The HSL library '" + name + "' (libhsl_path) was requested, but the HSL library '" +
                  hsl_loaded_name + "' was already loaded with libhsl_path: only one HSL library can be used in a process");
            }
            // the loaded library was not requested explicitly (e.g. the default library, loaded when the available solvers
            // were probed): switch to the requested one, unless an HSL solver is using it. A solver in use keeps calling the
            // function pointers of the library, which would be replaced (and, on Windows, unmapped by close_library)
            if (0 < hsl_number_users) {
               throw InvalidArgument("The HSL library '" + name + "' (libhsl_path) was requested, but the HSL library '" +
                  hsl_loaded_name + "' is in use by another solver: only one HSL library can be used at a time");
            }
         }

         LibraryHandle handle = open_library(name.c_str());
         if (handle == nullptr) {
            // an explicit library is never silently replaced by another one (e.g. the default library)
            if (explicit_request) {
               throw InvalidArgument("The HSL library '" + name + "' (libhsl_path) could not be loaded");
            }
            DEBUG << "Uno: could not load the HSL library '" << name << "' at runtime\n";
            return false;
         }
         if (hsl_handle != nullptr) {
            DEBUG << "Uno: switching from the HSL library '" << hsl_loaded_name << "' to '" << name << "' (libhsl_path)\n";
            close_library(hsl_handle);
         }
         hsl_handle = handle;
         hsl_loaded_name = name;
         hsl_loaded_explicitly = explicit_request;
         DEBUG << "Uno: loaded the HSL library '" << name << "' at runtime\n";
         resolve_symbols();
         return true;
      }
   } // anonymous namespace

   bool load_hsl_library(const std::string& user_library_name) {
      const std::lock_guard<std::mutex> lock(hsl_mutex);
      return load_hsl_library_locked(user_library_name);
   }

   HSLLibraryUse::HSLLibraryUse() {
      const std::lock_guard<std::mutex> lock(hsl_mutex);
      ++hsl_number_users;
   }

   HSLLibraryUse::~HSLLibraryUse() {
      const std::lock_guard<std::mutex> lock(hsl_mutex);
      --hsl_number_users;
   }

   void unload_hsl_library() {
      const std::lock_guard<std::mutex> lock(hsl_mutex);
      if (hsl_handle != nullptr) {
         close_library(hsl_handle);
      }
      hsl_handle = nullptr;
      hsl_loaded_name.clear();
      hsl_loaded_explicitly = false;
      hsl_libhsl_version = nullptr;
      hsl_ma57id = nullptr;
      hsl_ma57ad = nullptr;
      hsl_ma57bd = nullptr;
      hsl_ma57cd = nullptr;
      hsl_ma57dd = nullptr;
      hsl_ma57ed = nullptr;
      hsl_ma27id = nullptr;
      hsl_ma27ad = nullptr;
      hsl_ma27bd = nullptr;
      hsl_ma27cd = nullptr;
      hsl_ma86_default_control = nullptr;
      hsl_ma86_analyse = nullptr;
      hsl_ma86_factor = nullptr;
      hsl_ma86_solve = nullptr;
      hsl_ma86_finalise = nullptr;
      hsl_mc68_default_control = nullptr;
      hsl_mc68_order = nullptr;
   }

   namespace {
      // precondition: hsl_mutex is locked. The function pointers are read under the lock: another thread may be
      // switching libraries (with no solver alive)
      HSLAvailability inspect_symbols_locked() {
         HSLAvailability availability;
         availability.ma57 = hsl_ma57id && hsl_ma57ad && hsl_ma57bd && hsl_ma57cd && hsl_ma57dd && hsl_ma57ed;
         availability.ma27 = hsl_ma27id && hsl_ma27ad && hsl_ma27bd && hsl_ma27cd;
         availability.ma86 = hsl_ma86_default_control && hsl_ma86_analyse && hsl_ma86_factor && hsl_ma86_solve &&
            hsl_ma86_finalise && hsl_mc68_default_control && hsl_mc68_order;
         return availability;
      }
   } // namespace

   HSLAvailability hsl_availability(const std::string& user_library_name) {
      const std::lock_guard<std::mutex> lock(hsl_mutex);
      (void) load_hsl_library_locked(user_library_name);
      return inspect_symbols_locked();
   }

   bool ma57_symbols_available() {
      return hsl_availability().ma57;
   }

   bool ma27_symbols_available() {
      return hsl_availability().ma27;
   }

   bool ma86_symbols_available() {
      return hsl_availability().ma86;
   }

   // counterpart of LIBHSL_isfunctional of libhsl. It is not exported under that name: the symbol would clash with
   // that of the real libhsl when another HSL user (e.g. Ipopt) is in the same process
   bool hsl_library_is_functional() {
      const HSLAvailability availability = hsl_availability();
      return availability.ma57 || availability.ma27;
   }
} // namespace
