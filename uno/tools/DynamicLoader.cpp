// Copyright (c) 2026 Joris Gillis, Alexis Montoison and Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "DynamicLoader.hpp"
#include <cstring>
#include <cctype>
#include <cstdlib>
#include <vector>
#ifndef _WIN32
#include <dlfcn.h>
#endif

namespace uno {
#ifdef _WIN32
   namespace {
      // an absolute directory: drive and root ("C:\dir", "C:/dir") or UNC path ("\\server\share"). A drive-relative
      // ("C:dir", "C:") or relative entry (e.g. ".") would be resolved against a current directory
      bool is_absolute_directory(const std::string& directory) {
         const auto is_separator = [](char character) { return character == '\\' || character == '/'; };
         if (3 <= directory.size() && std::isalpha(static_cast<unsigned char>(directory[0])) && directory[1] == ':' &&
               is_separator(directory[2])) {
            return true;
         }
         return 2 <= directory.size() && is_separator(directory[0]) && is_separator(directory[1]);
      }

      bool is_file(const std::string& path) {
         const DWORD attributes = GetFileAttributesA(path.c_str());
         return attributes != INVALID_FILE_ATTRIBUTES && (attributes & FILE_ATTRIBUTE_DIRECTORY) == 0;
      }

      // directory of the executable
      std::string application_directory() {
         char path[MAX_PATH];
         const DWORD length = GetModuleFileNameA(nullptr, path, MAX_PATH);
         if (length == 0 || length == MAX_PATH) {
            return {};
         }
         std::string directory(path, length);
         const size_t separator = directory.find_last_of("\\/");
         return (separator == std::string::npos) ? std::string{} : directory.substr(0, separator);
      }

      // a library given by its bare name is searched in the directory of the executable, then in the directories of
      // PATH, but never in the current directory (where LoadLibraryA would also look): a DLL planted in the current
      // directory must not be loaded. Returns the absolute path of the library, or an empty string
      std::string find_library(const std::string& name) {
         std::vector<std::string> directories{application_directory()};
         if (const char* path = std::getenv("PATH"); path != nullptr) {
            std::string remaining_path{path};
            size_t start = 0;
            while (start <= remaining_path.size()) {
               const size_t end = remaining_path.find(';', start);
               std::string directory = remaining_path.substr(start, (end == std::string::npos) ? std::string::npos : end - start);
               // an empty, relative (e.g. ".") or drive-relative (e.g. "C:") entry would be resolved against a current
               // directory
               if (is_absolute_directory(directory)) {
                  directories.push_back(std::move(directory));
               }
               if (end == std::string::npos) {
                  break;
               }
               start = end + 1;
            }
         }
         for (const std::string& directory: directories) {
            if (!directory.empty()) {
               const std::string candidate = directory + "\\" + name;
               if (is_file(candidate)) {
                  return candidate;
               }
            }
         }
         return {};
      }
   } // namespace

   LibraryHandle open_library(const char* name) {
      const std::string library_name{name};
      std::string path;
      if (library_name.find_first_of("\\/") == std::string::npos) {
         path = find_library(library_name);
         if (path.empty()) {
            return nullptr;
         }
      }
      else {
         // a (relative or absolute) path: made absolute, so that its dependencies are searched in its directory first
         char full_path[MAX_PATH];
         const DWORD length = GetFullPathNameA(name, MAX_PATH, full_path, nullptr);
         if (length == 0 || length >= MAX_PATH) {
            return nullptr;
         }
         path.assign(full_path, length);
      }
      // the dependencies of the library (e.g. libgfortran) are searched in the directory of the library first
      return LoadLibraryExA(path.c_str(), nullptr, LOAD_WITH_ALTERED_SEARCH_PATH);
   }

   void close_library(LibraryHandle handle) {
      FreeLibrary(handle);
   }

   void* raw_symbol(LibraryHandle handle, const char* symbol) {
      return reinterpret_cast<void*>(GetProcAddress(handle, symbol));
   }
#else
   // resolve now, do not export the HSL symbols globally. RTLD_NODELETE: the library stays mapped after
   // close_library. Unmapping it would orphan the memory that it (or its runtime, e.g. gfortran or OpenMP) allocated
   // when it was loaded, and unloading such runtimes from a running process is unsafe. close_library only releases
   // the handle, and a later open_library of the same library reuses the mapped image
   LibraryHandle open_library(const char* name) {
      return dlopen(name, RTLD_NOW | RTLD_NODELETE);
   }

   void close_library(LibraryHandle handle) {
      dlclose(handle);
   }

   void* raw_symbol(LibraryHandle handle, const char* symbol) {
      return dlsym(handle, symbol);
   }
#endif

   // resolve a Fortran symbol by trying different manglings (the runtime libhsl may have been built by any compiler):
   // base, base_, lower_, lower, UPPER_, UPPER.
   void* resolve_symbol(LibraryHandle handle, const std::string& base) {
      std::string lower = base, upper = base;
      for (char& c: lower) {
         c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      }
      for (char& c: upper) {
         c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
      }
      const std::string candidates[] = {base, base + "_", lower + "_", lower, upper + "_", upper};
      for (const std::string& candidate: candidates) {
         void* symbol = raw_symbol(handle, candidate.c_str());
         if (symbol != nullptr) {
            return symbol;
         }
      }
      return nullptr;
   }

   // resolve the effective library name (explicit request > env > platform default)
   std::string resolve_library_name(const std::string& user_library_name, const char* env_library_name, const char* default_library) {
      if (!user_library_name.empty()) {
         return user_library_name;
      }
      // user_library_name empty
      const char* env_path = std::getenv(env_library_name);
      if (env_path != nullptr && 0 < strlen(env_path)) {
         return env_path;
      }
      return default_library;
   }
} // namespace