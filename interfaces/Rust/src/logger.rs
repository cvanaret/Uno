// Copyright (c) 2026 Alexis Montoison and Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

use std::os::raw::{c_char, c_void};
use std::panic::{self, AssertUnwindSafe};
use std::sync::Mutex;

use crate::callback::{can_replace_logger, in_logger, locked};
use crate::error::{check_model, Result, UnoError};
use crate::ffi;
use crate::ffi::uno_int;

type LoggerFn = dyn FnMut(&str) + Send;

struct Logger {
    closure: Box<LoggerFn>,
    // bytes of an incomplete UTF-8 character at the end of the previous buffer
    pending: Vec<u8>,
}

impl Logger {
    // passes the valid UTF-8 prefix of the pending bytes + buffer to the closure, keeps an incomplete trailing
    // character for the next buffer
    fn write(&mut self, buffer: &[u8]) {
        self.pending.extend_from_slice(buffer);
        let mut start = 0;
        while start < self.pending.len() {
            match std::str::from_utf8(&self.pending[start..]) {
                Ok(text) => {
                    (self.closure)(text);
                    start = self.pending.len();
                }
                Err(error) => {
                    let valid = start + error.valid_up_to();
                    if valid > start {
                        // SAFETY: validated by from_utf8
                        (self.closure)(unsafe { std::str::from_utf8_unchecked(&self.pending[start..valid]) });
                    }
                    match error.error_len() {
                        // invalid sequence: replace it
                        Some(length) => {
                            (self.closure)(char::REPLACEMENT_CHARACTER.encode_utf8(&mut [0; 4]));
                            start = valid + length;
                        }
                        // incomplete character at the end: keep it
                        None => {
                            start = valid;
                            break;
                        }
                    }
                }
            }
        }
        self.pending.drain(..start);
    }
}

// the logger stream of Uno is global
static LOGGER: Mutex<Option<Logger>> = Mutex::new(None);

/// Redirects the output of Uno (iteration logs, warnings, ...) to a closure, which receives chunks of text (not
/// necessarily whole lines). Replaces the previous closure. The output is global, shared by all the solvers.
///
/// The closure must not use the API of this crate: such a call panics, and the panic (as any panic of the closure)
/// is caught, the output being dropped.
///
/// Returns [`UnoError::SolveInProgress`] if called from a callback during a solve, or from the logger closure.
pub fn set_logger_stream<F>(closure: F) -> Result<()>
where
    F: FnMut(&str) + Send + 'static,
{
    replace_logger(Some(Box::new(closure)))
}

/// Resets the output of Uno to the standard output.
///
/// Returns [`UnoError::SolveInProgress`] if called from a callback during a solve, or from the logger closure.
pub fn reset_logger_stream() -> Result<()> {
    replace_logger(None)
}

fn replace_logger(closure: Option<Box<LoggerFn>>) -> Result<()> {
    if !can_replace_logger() {
        return Err(UnoError::SolveInProgress);
    }
    let function = if closure.is_some() { "uno_set_logger_stream_callback" } else { "uno_reset_logger_stream" };
    let mut new_logger = closure.map(|closure| Logger { closure, pending: Vec::new() });
    let previous = locked(|| -> Result<Option<Logger>> {
        // the C++ stream is replaced first: the previous stream is flushed (into the previous closure) and destroyed
        // SAFETY: the trampoline matches the callback type; it does not use user_data
        let ok = unsafe {
            if new_logger.is_some() {
                ffi::uno_set_logger_stream_callback(Some(logger_trampoline), std::ptr::null_mut())
            } else {
                ffi::uno_reset_logger_stream()
            }
        };
        check_model(ok, function)?;
        let mut logger = LOGGER.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
        Ok(std::mem::replace(&mut *logger, new_logger.take()))
    });
    // the closures are dropped after the locks are released (their Drop may use the API)
    drop(new_logger);
    drop(previous?);
    Ok(())
}

// SAFETY: Uno calls it with a buffer of "length" bytes. Called while the global lock is held (by the C function that
// writes to the logger)
unsafe extern "C" fn logger_trampoline(buffer: *const c_char, length: uno_int, _user_data: *mut c_void) -> uno_int {
    if buffer.is_null() || length <= 0 {
        return length.max(0);
    }
    let bytes = std::slice::from_raw_parts(buffer.cast::<u8>(), length as usize);
    // try_lock: a call to the C API from the logger closure writes to the logger again; this output is dropped
    if let Ok(mut logger) = LOGGER.try_lock() {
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
    use super::Logger;
    use std::sync::{Arc, Mutex};

    fn logger() -> (Logger, Arc<Mutex<Vec<String>>>) {
        let chunks = Arc::new(Mutex::new(Vec::new()));
        let recorded = Arc::clone(&chunks);
        let closure = Box::new(move |text: &str| recorded.lock().unwrap().push(text.to_owned()));
        (Logger { closure, pending: Vec::new() }, chunks)
    }

    #[test]
    fn utf8_character_split_between_buffers() {
        let (mut logger, chunks) = logger();
        let text = "ρ = 1, ∇f(x) ≤ 1e-8";
        let bytes = text.as_bytes();
        // split inside the 3-byte character ∇
        let split = text.find('∇').unwrap() + 1;
        logger.write(&bytes[..split]);
        assert_eq!(logger.pending.len(), 1);
        logger.write(&bytes[split..]);
        assert!(logger.pending.is_empty());
        assert_eq!(chunks.lock().unwrap().concat(), text);
    }

    #[test]
    fn byte_by_byte() {
        let (mut logger, chunks) = logger();
        let text = "Uno: αβγ ✓\n";
        for byte in text.as_bytes() {
            logger.write(std::slice::from_ref(byte));
        }
        assert_eq!(chunks.lock().unwrap().concat(), text);
    }

    #[test]
    fn invalid_utf8_is_replaced() {
        let (mut logger, chunks) = logger();
        logger.write(b"a\xffb");
        assert_eq!(chunks.lock().unwrap().concat(), "a\u{FFFD}b");
        assert!(logger.pending.is_empty());
    }
}
