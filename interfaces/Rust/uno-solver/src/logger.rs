// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The logger streams of Uno: the logger stream of each solver (Solver::set_logger_stream), and the default logger
// stream, shared by the solvers without their own (set_default_logger_stream).

use std::cell::{Cell, RefCell, UnsafeCell};
use std::os::raw::{c_char, c_void};
use std::panic::{self, AssertUnwindSafe};
use std::sync::Mutex;

use crate::callback::{can_replace_logger, in_logger, locked, PanicPayload, PanicSlot};
use crate::error::{check_model, Result, UnoError};
use crate::ffi;
use crate::ffi::uno_int;

/// Decodes the output of Uno (bytes, possibly cut in the middle of a UTF-8 character) as text.
#[derive(Default)]
pub(crate) struct Utf8Decoder {
    // bytes of an incomplete UTF-8 character at the end of the previous buffer
    pending: Vec<u8>,
}

impl Utf8Decoder {
    // decodes the pending bytes + buffer (invalid sequences are replaced), keeps an incomplete trailing character for
    // the next buffer
    pub(crate) fn decode(&mut self, buffer: &[u8]) -> String {
        let mut bytes = std::mem::take(&mut self.pending);
        bytes.extend_from_slice(buffer);
        self.pending = bytes.split_off(complete_length(&bytes));
        match String::from_utf8(bytes) {
            Ok(text) => text,
            Err(error) => String::from_utf8_lossy(error.as_bytes()).into_owned(),
        }
    }
}

// the length of the bytes without their incomplete trailing UTF-8 character, if any
fn complete_length(bytes: &[u8]) -> usize {
    let mut start = 0;
    loop {
        match std::str::from_utf8(&bytes[start..]) {
            Ok(_) => return bytes.len(),
            Err(error) => match error.error_len() {
                // invalid sequence (replaced when decoded): continue after it
                Some(length) => start += error.valid_up_to() + length,
                // incomplete character at the end
                None => return start + error.valid_up_to(),
            },
        }
    }
}

/// Passes the output of Uno to a closure, as text.
pub(crate) struct Utf8Writer<C: ?Sized> {
    decoder: Utf8Decoder,
    closure: Box<C>,
}

impl<C: ?Sized + FnMut(&str)> Utf8Writer<C> {
    pub(crate) fn new(closure: Box<C>) -> Self {
        Self { decoder: Utf8Decoder::default(), closure }
    }

    // the bytes are decoded before the closure is called: if it panics, they are not passed again
    pub(crate) fn write(&mut self, buffer: &[u8]) {
        let text = self.decoder.decode(buffer);
        self.write_text(&text);
    }

    pub(crate) fn write_text(&mut self, text: &str) {
        if !text.is_empty() {
            (self.closure)(text);
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────
// Logger stream of a solver
// ─────────────────────────────────────────────────────────────────────────

type SolverLoggerFn<'a> = dyn FnMut(&str) + 'a;

/// The logger closure of a solver. Its address is the user_data of the C logger stream of the solver.
pub(crate) struct SolverLogger<'a> {
    writer: UnsafeCell<Utf8Writer<SolverLoggerFn<'a>>>,
    // the closure is running: output written meanwhile (e.g. a warning of a function of the C API called by the
    // closure) is queued and passed to the closure once it returns
    in_use: Cell<bool>,
    queued: RefCell<Vec<u8>>,
    // the queued output has its own decoder: it is not inserted in the middle of a character of the output
    queued_decoder: RefCell<Utf8Decoder>,
    panic: RefCell<PanicSlot>,
}

impl<'a> SolverLogger<'a> {
    pub(crate) fn new(closure: Box<SolverLoggerFn<'a>>) -> Self {
        Self {
            writer: UnsafeCell::new(Utf8Writer::new(closure)),
            in_use: Cell::new(false),
            queued: RefCell::new(Vec::new()),
            queued_decoder: RefCell::new(Utf8Decoder::default()),
            panic: RefCell::new(PanicSlot::default()),
        }
    }

    pub(crate) fn take_panic(&self) -> Option<PanicPayload> {
        self.panic.borrow_mut().take()
    }
}

// SAFETY: Uno calls it with a buffer of "length" bytes, and the user_data registered in Solver::set_logger_stream,
// which points to the SolverLogger owned by the Solver. The closure is called only by the outermost call (in_use): the
// &mut to the writer is unique
pub(crate) unsafe extern "C" fn solver_logger_trampoline(
    buffer: *const c_char,
    length: uno_int,
    user_data: *mut c_void,
) -> uno_int {
    if buffer.is_null() || length <= 0 {
        return length.max(0);
    }
    let logger = &*user_data.cast::<SolverLogger<'_>>();
    let bytes = std::slice::from_raw_parts(buffer.cast::<u8>(), length as usize);
    if logger.in_use.get() {
        logger.queued.borrow_mut().extend_from_slice(bytes);
        return length;
    }
    logger.in_use.set(true);
    let writer = &mut *logger.writer.get();
    // a panic must not unwind into C++: it is stored, and resumed by the Solver once the C function returns
    logger.panic.borrow_mut().run((), || {
        writer.write(bytes);
        loop {
            let queued = std::mem::take(&mut *logger.queued.borrow_mut());
            if queued.is_empty() {
                break;
            }
            let text = logger.queued_decoder.borrow_mut().decode(&queued);
            writer.write_text(&text);
        }
    });
    logger.in_use.set(false);
    // the number of bytes written: anything else makes the C++ stream fail
    length
}

// ─────────────────────────────────────────────────────────────────────────
// Default logger stream
// ─────────────────────────────────────────────────────────────────────────

type DefaultLoggerFn = dyn FnMut(&str) + Send;

// the default logger stream of Uno is global
static DEFAULT_LOGGER: Mutex<Option<Utf8Writer<DefaultLoggerFn>>> = Mutex::new(None);

/// Redirects the output of the solvers without their own logger stream (see [`crate::Solver::set_logger_stream`])
/// to a closure, which receives chunks of text (not necessarily whole lines). Replaces the previous closure. The
/// default logger stream is global (standard output by default).
///
/// A panic of the closure is caught, and its output dropped. Output written to the default stream by the closure
/// itself (e.g. a warning of a solver without stream that it uses) is dropped; a solver with its own stream used by
/// the closure writes to its stream.
///
/// Returns [`UnoError::SolveInProgress`] if called from a callback during a solve, or from the logger closure.
pub fn set_default_logger_stream<F>(closure: F) -> Result<()>
where
    F: FnMut(&str) + Send + 'static,
{
    replace_default_logger(Some(Box::new(closure)))
}

/// Resets the default logger stream to the standard output.
///
/// Returns [`UnoError::SolveInProgress`] if called from a callback during a solve, or from the logger closure.
pub fn reset_default_logger_stream() -> Result<()> {
    replace_default_logger(None)
}

fn replace_default_logger(closure: Option<Box<DefaultLoggerFn>>) -> Result<()> {
    if !can_replace_logger() {
        return Err(UnoError::SolveInProgress);
    }
    let function = if closure.is_some() { "uno_set_logger_stream_callback" } else { "uno_reset_logger_stream" };
    let mut new_logger = closure.map(Utf8Writer::new);
    let previous = locked(|| -> Result<Option<Utf8Writer<DefaultLoggerFn>>> {
        // the C++ stream is replaced first: the previous stream is flushed (into the previous closure) and destroyed
        // SAFETY: the trampoline matches the callback type; it does not use user_data
        let status = unsafe {
            if new_logger.is_some() {
                ffi::uno_set_logger_stream_callback(Some(default_logger_trampoline), std::ptr::null_mut())
            } else {
                ffi::uno_reset_logger_stream()
            }
        };
        check_model(status, function)?;
        let mut logger = DEFAULT_LOGGER.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
        Ok(std::mem::replace(&mut *logger, new_logger.take()))
    });
    // the closures are dropped after the locks are released (their Drop may use the API)
    drop(new_logger);
    drop(previous?);
    Ok(())
}

// SAFETY: Uno calls it with a buffer of "length" bytes. Called while the global lock is held (by the C function that
// writes to the logger)
unsafe extern "C" fn default_logger_trampoline(
    buffer: *const c_char,
    length: uno_int,
    _user_data: *mut c_void,
) -> uno_int {
    if buffer.is_null() || length <= 0 {
        return length.max(0);
    }
    let bytes = std::slice::from_raw_parts(buffer.cast::<u8>(), length as usize);
    // try_lock: output written by the closure itself (the lock is held) is dropped
    if let Ok(mut logger) = DEFAULT_LOGGER.try_lock() {
        if let Some(logger) = logger.as_mut() {
            // a panic must not unwind into C++: the output of a panicking closure is dropped
            let _ = panic::catch_unwind(AssertUnwindSafe(|| in_logger(|| logger.write(bytes))));
        }
    }
    // the number of bytes written: anything else makes the C++ stream fail
    length
}

#[cfg(test)]
mod tests {
    use super::Utf8Writer;

    // output queued while the closure runs is not inserted in the middle of a character of the previous buffer
    #[test]
    fn queued_output_does_not_split_characters() {
        use super::{solver_logger_trampoline, SolverLogger};
        use std::cell::{Cell, RefCell};
        use std::os::raw::c_void;

        let output = RefCell::new(String::new());
        let logger_address: Cell<*mut c_void> = Cell::new(std::ptr::null_mut());
        let nested = Cell::new(true);
        let logger = Box::new(SolverLogger::new(Box::new(|text: &str| {
            output.borrow_mut().push_str(text);
            if nested.replace(false) {
                let text = b"[nested]";
                // SAFETY: the logger is alive; reentrant call, as from a function of the C API called by the closure
                unsafe { solver_logger_trampoline(text.as_ptr().cast(), text.len() as _, logger_address.get()) };
            }
        })));
        logger_address.set((&*logger as *const SolverLogger<'_>).cast_mut().cast());
        // "é" (0xC3 0xA9) split between two buffers
        for buffer in [&b"ab\xC3"[..], &b"\xA9cd"[..]] {
            // SAFETY: the logger is alive
            unsafe { solver_logger_trampoline(buffer.as_ptr().cast(), buffer.len() as _, logger_address.get()) };
        }
        drop(logger);
        let output = output.into_inner();
        assert!(!output.contains(char::REPLACEMENT_CHARACTER), "{output:?}");
        assert_eq!(output.replace("[nested]", ""), "ab\u{e9}cd");
        assert_eq!(output.matches("[nested]").count(), 1);
    }

    // the bytes passed to the closure are not passed again if it panics
    #[test]
    fn writer_does_not_write_again_after_a_panic() {
        let output = std::rc::Rc::new(std::cell::RefCell::new(String::new()));
        let captured = std::rc::Rc::clone(&output);
        let mut writer: Utf8Writer<dyn FnMut(&str)> = Utf8Writer::new(Box::new(move |text: &str| {
            if text.contains("panic") {
                panic!("panic in closure");
            }
            captured.borrow_mut().push_str(text);
        }));
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| writer.write(b"panic")));
        assert!(result.is_err());
        writer.write(b"next");
        assert_eq!(*output.borrow(), "next");
    }
    use std::sync::{Arc, Mutex};

    type Writer = Utf8Writer<dyn FnMut(&str)>;

    fn writer() -> (Writer, Arc<Mutex<Vec<String>>>) {
        let chunks = Arc::new(Mutex::new(Vec::new()));
        let recorded = Arc::clone(&chunks);
        let closure: Box<dyn FnMut(&str)> = Box::new(move |text: &str| recorded.lock().unwrap().push(text.to_owned()));
        (Utf8Writer::new(closure), chunks)
    }

    #[test]
    fn utf8_character_split_between_buffers() {
        let (mut writer, chunks) = writer();
        let text = "ρ = 1, ∇f(x) ≤ 1e-8";
        let bytes = text.as_bytes();
        // split inside the 3-byte character ∇
        let split = text.find('∇').unwrap() + 1;
        writer.write(&bytes[..split]);
        assert_eq!(writer.decoder.pending.len(), 1);
        writer.write(&bytes[split..]);
        assert!(writer.decoder.pending.is_empty());
        assert_eq!(chunks.lock().unwrap().concat(), text);
    }

    #[test]
    fn byte_by_byte() {
        let (mut writer, chunks) = writer();
        let text = "Uno: αβγ ✓\n";
        for byte in text.as_bytes() {
            writer.write(std::slice::from_ref(byte));
        }
        assert_eq!(chunks.lock().unwrap().concat(), text);
    }

    #[test]
    fn invalid_utf8_is_replaced() {
        let (mut writer, chunks) = writer();
        writer.write(b"a\xffb");
        assert_eq!(chunks.lock().unwrap().concat(), "a\u{FFFD}b");
        assert!(writer.decoder.pending.is_empty());
    }
}
