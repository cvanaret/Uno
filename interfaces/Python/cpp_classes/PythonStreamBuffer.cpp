// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cstring>
#include "PythonStreamBuffer.hpp"

namespace uno {
   namespace {
      // false once the interpreter is being finalized
      bool python_is_available() {
#if PY_VERSION_HEX >= 0x030D0000
         return Py_IsInitialized() && !Py_IsFinalizing();
#else
         return Py_IsInitialized() && !_Py_IsFinalizing();
#endif
      }
   } // namespace

   PythonStreamBuffer::PythonStreamBuffer(const pybind11::object& stream):
         write_function(stream.attr("write")),
         // flush is optional: an object with a write method is a valid stream
         flush_function(pybind11::getattr(stream, "flush", pybind11::none())) {
   }

   PythonStreamBuffer::~PythonStreamBuffer() {
      try {
         // during the finalization of the interpreter (e.g. a solver destroyed at exit), the GIL cannot be acquired
         if (python_is_available()) {
            this->write_pending_text();
         }
      }
      catch (...) {
         // the Python stream may already be closed: drop the remaining output
      }
   }

   std::streamsize PythonStreamBuffer::xsputn(const char* s, std::streamsize n) {
      this->pending_text.append(s, static_cast<size_t>(n));
      if (std::memchr(s, '\n', static_cast<size_t>(n)) != nullptr) {
         this->write_pending_text();
      }
      return n;
   }

   int PythonStreamBuffer::overflow(int c) {
      if (c != traits_type::eof()) {
         this->pending_text.push_back(traits_type::to_char_type(c));
         if (c == '\n') {
            this->write_pending_text();
         }
      }
      return traits_type::not_eof(c);
   }

   int PythonStreamBuffer::sync() {
      this->write_pending_text();
      pybind11::gil_scoped_acquire gil;
      if (!this->flush_function.is_none()) {
         this->flush_function();
      }
      return 0;
   }

   void PythonStreamBuffer::write_pending_text() {
      if (!this->pending_text.empty()) {
         pybind11::gil_scoped_acquire gil;
         this->write_function(this->pending_text);
         this->pending_text.clear();
      }
   }
} // namespace
