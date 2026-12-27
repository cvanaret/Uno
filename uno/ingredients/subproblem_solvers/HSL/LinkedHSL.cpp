// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "LinkedHSL.hpp"

#ifdef HSL_STATIC_LINKING
// a static libhsl is part of Uno and cannot be swapped: the libHSL extensions are called directly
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
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#define UNO_STRINGIFY_(x) #x
#define UNO_STRINGIFY(x) UNO_STRINGIFY_(x)

namespace uno {
   namespace {
      using LIBHSL_isfunctional_fp = bool (*)();
      using LIBHSL_version_fp = void (*)(int* major, int* minor, int* patch);

      struct LibHSLExtensions {
         LIBHSL_isfunctional_fp isfunctional{nullptr};
         LIBHSL_version_fp version{nullptr};
      };

      // a routine that Uno imports from every HSL library (libHSL, libcoinhsl, ...): it identifies the library that
      // provides the HSL routines. Its name is the one Uno was linked against (Fortran name mangling of this build)
      const char* const hsl_anchor_symbol = UNO_STRINGIFY(FC_GLOBAL(ma27id, MA27ID));

      // an object of the module (libuno, or the executable Uno is compiled into) that imports the HSL routines
      const char module_marker = 0;

#ifdef _WIN32
      void* to_object_pointer(FARPROC procedure) {
         return reinterpret_cast<void*>(procedure);
      }

      // the DLL in the import table of a module that exports a given symbol. The DLLs of the import table are loaded
      // with the module. GetProcAddress, unlike dlsym, does not search the dependencies of a module
      HMODULE find_imported_module(HMODULE module, const char* symbol) {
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
            const char* dll_name = reinterpret_cast<const char*>(base + descriptor->Name);
            const HMODULE dll = GetModuleHandleA(dll_name);
            if (dll != nullptr && GetProcAddress(dll, symbol) != nullptr) {
               return dll;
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
         const HMODULE hsl = find_imported_module(self, hsl_anchor_symbol);
         if (hsl == nullptr) {
            return extensions;
         }
         // the library is a load-time dependency of Uno: the pointers stay valid
         extensions.isfunctional = reinterpret_cast<LIBHSL_isfunctional_fp>(
            to_object_pointer(GetProcAddress(hsl, "LIBHSL_isfunctional")));
         extensions.version = reinterpret_cast<LIBHSL_version_fp>(
            to_object_pointer(GetProcAddress(hsl, "LIBHSL_version")));
         return extensions;
      }
#else
      // a symbol of a given object (dlsym with a handle also searches the dependencies of the object)
      void* own_symbol(void* handle, const Dl_info& object, const char* symbol) {
         void* address = dlsym(handle, symbol);
         Dl_info symbol_info{};
         if (address == nullptr || dladdr(address, &symbol_info) == 0 || symbol_info.dli_fbase != object.dli_fbase) {
            return nullptr;
         }
         return address;
      }

      LibHSLExtensions find_libhsl_extensions() {
         LibHSLExtensions extensions;
         // the module that imports the HSL routines. Its dependencies are searched, even if Uno was loaded with
         // RTLD_LOCAL (e.g. by Python or Julia), which RTLD_DEFAULT would miss
         Dl_info self_info{};
         void* self = nullptr;
         if (dladdr(&module_marker, &self_info) != 0 && self_info.dli_fname != nullptr) {
            self = dlopen(self_info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
         }
         if (self == nullptr) {
            // e.g. the main executable, whose path dladdr may not report: the global scope
            self = dlopen(nullptr, RTLD_LAZY);
         }
         if (self == nullptr) {
            return extensions;
         }
         // the library that provides the HSL routines
         void* anchor = dlsym(self, hsl_anchor_symbol);
         Dl_info hsl_info{};
         void* hsl = nullptr;
         if (anchor != nullptr && dladdr(anchor, &hsl_info) != 0 && hsl_info.dli_fname != nullptr) {
            hsl = dlopen(hsl_info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
         }
         dlclose(self);
         if (hsl == nullptr) {
            return extensions;
         }
         extensions.isfunctional = reinterpret_cast<LIBHSL_isfunctional_fp>(own_symbol(hsl, hsl_info, "LIBHSL_isfunctional"));
         extensions.version = reinterpret_cast<LIBHSL_version_fp>(own_symbol(hsl, hsl_info, "LIBHSL_version"));
         // RTLD_NOLOAD only incremented the reference count: the library is a load-time dependency of Uno and stays
         // loaded, the pointers stay valid
         dlclose(hsl);
         return extensions;
      }
#endif

      // looked up once (thread-safe initialization)
      const LibHSLExtensions& libhsl_extensions() {
         static const LibHSLExtensions extensions = [] {
            const LibHSLExtensions found_extensions = find_libhsl_extensions();
            DEBUG << "Uno: the linked HSL library " << (found_extensions.isfunctional ? "provides" : "does not provide")
                  << " LIBHSL_isfunctional\n";
            return found_extensions;
         }();
         return extensions;
      }
   } // namespace

   bool linked_hsl_is_functional() {
      const LibHSLExtensions& extensions = libhsl_extensions();
      // a library without the libHSL extensions (e.g. libcoinhsl) provides the HSL routines
      return (extensions.isfunctional == nullptr) || extensions.isfunctional();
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
#endif // HSL_STATIC_LINKING
