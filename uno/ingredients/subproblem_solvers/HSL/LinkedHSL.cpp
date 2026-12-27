// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "LinkedHSL.hpp"

#if defined(HSL_STATIC_LINKING) && defined(HSL_STATIC_WITHOUT_EXTENSIONS)
// a static HSL library without the libHSL extensions (e.g. a static libcoinhsl), detected at configure time: it provides
// the HSL routines, and does not report its version
namespace uno {
   bool linked_hsl_is_functional() {
      return true;
   }

   bool linked_hsl_version(int& /*major*/, int& /*minor*/, int& /*patch*/) {
      return false;
   }
} // namespace

#elif defined(HSL_STATIC_LINKING)
// a static libhsl is part of Uno and cannot be swapped: the libHSL extensions (detected at configure time) are called
// directly
extern "C" {
   bool LIBHSL_isfunctional();
   void LIBHSL_version(int* major, int* minor, int* patch);
}

namespace uno {
   bool linked_hsl_is_functional() {
      return LIBHSL_isfunctional();
   }

   bool linked_hsl_version(int& major, int& minor, int& patch) {
      LIBHSL_version(&major, &minor, &patch);
      return true;
   }
} // namespace

#else // shared libhsl
#include "fortran_interface.h"
#include "tools/Logger.hpp"
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <cstdint>
#include <cstring>
#else
#include <dlfcn.h>
#endif

// a routine that Uno imports from every HSL library (libHSL, libcoinhsl, ...): it identifies the library that provides
// the HSL routines. Its name is the one Uno was linked against (Fortran name mangling of this build)
#define UNO_HSL_ANCHOR FC_GLOBAL(ma27id, MA27ID)
#define UNO_STRINGIFY_(x) #x
#define UNO_STRINGIFY(x) UNO_STRINGIFY_(x)

#ifndef _WIN32
// same signature as in MA27Solver.cpp
extern "C" void UNO_HSL_ANCHOR(int ICNTL[], double CNTL[]);
#endif

namespace uno {
   namespace {
      using LIBHSL_isfunctional_fp = bool (*)();
      using LIBHSL_version_fp = void (*)(int* major, int* minor, int* patch);

      struct LibHSLExtensions {
         // whether the library that provides the HSL routines was located. If not, the extensions are unknown
         bool library_located{false};
         LIBHSL_isfunctional_fp isfunctional{nullptr};
         LIBHSL_version_fp version{nullptr};
      };

      const char* const hsl_anchor_symbol = UNO_STRINGIFY(UNO_HSL_ANCHOR);

      // an object of the module (libuno, or the executable Uno is compiled into) that imports the HSL routines
      const char module_marker = 0;

#ifdef _WIN32
      void* to_object_pointer(FARPROC procedure) {
         return reinterpret_cast<void*>(procedure);
      }

      // the module that defines the routine to which a given import of a module is bound. The import address table (IAT)
      // of the module, filled by the loader, holds the address of the routine that the module calls: the module that
      // contains this address is the one that defines it, even if the imported DLL forwards it to another DLL.
      // Only the import directory is searched: a delay-loaded DLL (/DELAYLOAD) is not found
      HMODULE find_bound_module(HMODULE module, const char* symbol) {
         const auto* base = reinterpret_cast<const unsigned char*>(module);
         const auto* dos_header = reinterpret_cast<const IMAGE_DOS_HEADER*>(base);
         if (dos_header->e_magic != IMAGE_DOS_SIGNATURE) {
            return nullptr;
         }
         const auto* nt_headers = reinterpret_cast<const IMAGE_NT_HEADERS*>(base + dos_header->e_lfanew);
         if (nt_headers->Signature != IMAGE_NT_SIGNATURE) {
            return nullptr;
         }
         const IMAGE_DATA_DIRECTORY& import_directory =
            nt_headers->OptionalHeader.DataDirectory[IMAGE_DIRECTORY_ENTRY_IMPORT];
         if (import_directory.VirtualAddress == 0 || import_directory.Size == 0) {
            return nullptr;
         }
         for (const auto* descriptor = reinterpret_cast<const IMAGE_IMPORT_DESCRIPTOR*>(base + import_directory.VirtualAddress);
               descriptor->Name != 0; ++descriptor) {
            // the import name table (INT) gives the names of the imports, the IAT their addresses, in the same order
            if (descriptor->OriginalFirstThunk == 0) {
               continue;
            }
            const auto* name_entry = reinterpret_cast<const IMAGE_THUNK_DATA*>(base + descriptor->OriginalFirstThunk);
            const auto* address_entry = reinterpret_cast<const IMAGE_THUNK_DATA*>(base + descriptor->FirstThunk);
            for (; name_entry->u1.AddressOfData != 0; ++name_entry, ++address_entry) {
               if (IMAGE_SNAP_BY_ORDINAL(name_entry->u1.Ordinal)) {
                  continue;
               }
               const auto* import = reinterpret_cast<const IMAGE_IMPORT_BY_NAME*>(base + name_entry->u1.AddressOfData);
               if (std::strcmp(reinterpret_cast<const char*>(import->Name), symbol) != 0) {
                  continue;
               }
               const auto bound_address = static_cast<std::uintptr_t>(address_entry->u1.Function);
               HMODULE defining_module = nullptr;
               if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                     reinterpret_cast<LPCSTR>(bound_address), &defining_module) == 0) {
                  return nullptr;
               }
               return defining_module;
            }
         }
         return nullptr;
      }

      LibHSLExtensions find_libhsl_extensions() {
         LibHSLExtensions extensions;
         HMODULE self = nullptr;
         if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
               &module_marker, &self) == 0) {
            return extensions;
         }
         const HMODULE hsl = find_bound_module(self, hsl_anchor_symbol);
         if (hsl == nullptr) {
            return extensions;
         }
         extensions.library_located = true;
         // the library is a load-time dependency of Uno: the pointers stay valid
         extensions.isfunctional = reinterpret_cast<LIBHSL_isfunctional_fp>(
            to_object_pointer(GetProcAddress(hsl, "LIBHSL_isfunctional")));
         extensions.version = reinterpret_cast<LIBHSL_version_fp>(
            to_object_pointer(GetProcAddress(hsl, "LIBHSL_version")));
         return extensions;
      }
#else
      // a symbol defined by a given object. dlsym with a handle also searches the dependencies of the object: a symbol
      // found in a dependency is rejected. The libHSL extensions must be exported by the HSL library itself, which
      // excludes a library that would delegate them to one of its dependencies
      void* own_symbol(void* handle, const Dl_info& object, const char* symbol) {
         void* address = dlsym(handle, symbol);
         Dl_info symbol_info{};
         if (address == nullptr || dladdr(address, &symbol_info) == 0 || symbol_info.dli_fbase != object.dli_fbase) {
            return nullptr;
         }
         return address;
      }

      // the library to which the calls of Uno to the HSL routines are bound, opened with RTLD_NOLOAD (nullptr if it was
      // not located). hsl_info describes the library
      void* find_hsl_library(Dl_info& hsl_info) {
         Dl_info self_info{};
         if (dladdr(&module_marker, &self_info) == 0) {
            self_info = Dl_info{};
         }
         // in position-independent code (libuno, a PIE executable), the address of an imported routine is loaded from
         // the GOT, which the dynamic linker fills with the same lookup scope as the calls: it is the routine that Uno
         // calls, even if Uno was loaded with RTLD_LOCAL (e.g. by Python or Julia) or another HSL library loaded in the
         // global scope (e.g. by the host process) interposes
         const void* anchor = reinterpret_cast<const void*>(&UNO_HSL_ANCHOR);
         if (dladdr(anchor, &hsl_info) == 0 || hsl_info.dli_fbase == self_info.dli_fbase) {
            // in a non-PIE executable, the address is that of the canonical PLT entry in the executable itself, which
            // also exports the symbol: the routine is the next definition after the executable in the lookup order
            const void* next_anchor = dlsym(RTLD_NEXT, hsl_anchor_symbol);
            if (next_anchor == nullptr || dladdr(next_anchor, &hsl_info) == 0) {
               return nullptr;
            }
         }
         if (hsl_info.dli_fname == nullptr || hsl_info.dli_fbase == self_info.dli_fbase) {
            return nullptr;
         }
         // the library is reopened by the file name that dladdr reports. This holds for an ordinary load-time dependency
         // (DT_NEEDED), not necessarily for a library loaded in another linker namespace (dlmopen)
         return dlopen(hsl_info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
      }

      LibHSLExtensions find_libhsl_extensions() {
         LibHSLExtensions extensions;
         Dl_info hsl_info{};
         void* hsl = find_hsl_library(hsl_info);
         if (hsl == nullptr) {
            return extensions;
         }
         extensions.library_located = true;
         extensions.isfunctional = reinterpret_cast<LIBHSL_isfunctional_fp>(own_symbol(hsl, hsl_info, "LIBHSL_isfunctional"));
         extensions.version = reinterpret_cast<LIBHSL_version_fp>(own_symbol(hsl, hsl_info, "LIBHSL_version"));
         // RTLD_NOLOAD only incremented the reference count: the library is a load-time dependency of Uno and stays
         // loaded, the pointers stay valid
         dlclose(hsl);
         return extensions;
      }
#endif

      // looked up once (thread-safe initialization). Nothing is logged here: the logger level is that of the thread and
      // solve that happens to call first
      const LibHSLExtensions& libhsl_extensions() {
         static const LibHSLExtensions extensions = find_libhsl_extensions();
         return extensions;
      }
   } // namespace

   bool linked_hsl_is_functional() {
      const LibHSLExtensions& extensions = libhsl_extensions();
      if (!extensions.library_located) {
         // should not happen: the HSL routines are load-time dependencies of Uno. Uno cannot tell whether the library is
         // the dummy libhsl, and assumes that it provides the HSL routines (as libcoinhsl does)
         WARNING << "Uno could not locate the HSL library it was linked against (" << hsl_anchor_symbol <<
            "): assuming that it provides the HSL routines. If it is the dummy libhsl, select another linear solver\n";
         return true;
      }
      if (extensions.isfunctional == nullptr) {
         // a library without the libHSL extensions (e.g. libcoinhsl) provides the HSL routines
         DEBUG << "The linked HSL library does not provide LIBHSL_isfunctional: assuming that it provides the HSL routines\n";
         return true;
      }
      return extensions.isfunctional();
   }

   bool linked_hsl_version(int& major, int& minor, int& patch) {
      const LibHSLExtensions& extensions = libhsl_extensions();
      if (extensions.version == nullptr) {
         return false;
      }
      extensions.version(&major, &minor, &patch);
      return true;
   }
} // namespace

#undef UNO_STRINGIFY
#undef UNO_STRINGIFY_
#undef UNO_HSL_ANCHOR
#endif // HSL_STATIC_LINKING
