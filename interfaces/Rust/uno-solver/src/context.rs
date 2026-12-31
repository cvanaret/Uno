// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

use std::any::Any;
use std::os::raw::c_void;
use std::ptr::NonNull;

use crate::ffi;

// The workspace attached to a C evaluation context: a pointer obtained with Box::into_raw on a Box<Workspace> (the
// outer Box makes the pointer thin), dropped by the workspace destructor of the model when Uno destroys the context
type Workspace = Box<dyn Any>;

/// The evaluation context of the point at which a closure of a [`crate::Problem`] is evaluated.
///
/// Uno evaluates the points it holds at the same time (e.g. the current iterate and the trial iterate) in different
/// contexts. Every closure of the problem receives the context of the evaluated point as its last argument, and can
/// attach to it a *workspace* (any `'static` value) that keeps the quantities computed at that point, so that the
/// other closures evaluated at the same point can reuse them. Closures that do not need it ignore it (`_context`).
///
/// * A new context has no workspace: e.g. create it at the first evaluation with
///   [`workspace_or_insert_with`](Self::workspace_or_insert_with).
/// * A context is not bound to a point: it may be reused for another point (e.g. a trial iterate rejected by the
///   globalization strategy). The quantities stored in a workspace are therefore valid only if `x` is the point at
///   which they were computed: store `x` in the workspace, compare it with the `x` of the evaluation, and recompute
///   the quantities if `x` is new.
/// * The workspaces are dropped when Uno destroys its contexts, before [`crate::Solver::solve`] returns: they do not
///   carry over from one solve to the next.
///
/// The closures receive it as `&mut EvaluationContext`: it cannot be created, moved or kept outside the call.
pub struct EvaluationContext {
    // owned by Uno and valid only during the call of the closure, which borrows the EvaluationContext
    context: NonNull<ffi::uno_evaluation_context>,
}

impl EvaluationContext {
    // SAFETY: "context" is the context passed by Uno to an evaluation callback (not null, valid during the call)
    pub(crate) unsafe fn from_raw(context: *mut ffi::uno_evaluation_context) -> Option<Self> {
        NonNull::new(context).map(|context| Self { context })
    }

    fn raw_workspace(&self) -> Option<NonNull<Workspace>> {
        let mut workspace: *mut c_void = std::ptr::null_mut();
        // SAFETY: valid context and output pointer. Not locked: called by a closure during a solve, which holds the lock
        let status = unsafe { ffi::uno_evaluation_context_get_workspace(self.context.as_ptr(), &mut workspace) };
        if status == ffi::UNO_STATUS_SUCCESS {
            NonNull::new(workspace.cast::<Workspace>())
        } else {
            None
        }
    }

    /// Returns whether a workspace (of any type) is attached to the context.
    pub fn has_workspace(&self) -> bool {
        self.raw_workspace().is_some()
    }

    /// Returns the workspace of the context, if one of type `T` is attached.
    pub fn workspace<T: Any>(&self) -> Option<&T> {
        // SAFETY: the workspaces are attached by set_workspace only: a valid Box<Workspace>, owned by the context
        self.raw_workspace().and_then(|workspace| unsafe { workspace.as_ref() }.downcast_ref::<T>())
    }

    /// Returns the workspace of the context mutably, if one of type `T` is attached.
    pub fn workspace_mut<T: Any>(&mut self) -> Option<&mut T> {
        // SAFETY: see workspace; the context is borrowed mutably, so this is the only reference
        self.raw_workspace().and_then(|mut workspace| unsafe { workspace.as_mut() }.downcast_mut::<T>())
    }

    /// Attaches `workspace` to the context, and returns it. A workspace previously attached (of any type) is dropped.
    pub fn set_workspace<T: Any>(&mut self, workspace: T) -> &mut T {
        let previous = self.raw_workspace();
        let new = Box::into_raw(Box::new(Box::new(workspace) as Workspace));
        // SAFETY: valid context; the workspace is owned by the context from now on
        let status = unsafe { ffi::uno_evaluation_context_set_workspace(self.context.as_ptr(), new.cast()) };
        // the C function fails only with a null context, which from_raw excludes
        assert_eq!(status, ffi::UNO_STATUS_SUCCESS, "uno_evaluation_context_set_workspace failed");
        // SAFETY: the previous workspace is no longer referred to by the context: it is owned here
        drop(previous.map(|previous| unsafe { Box::from_raw(previous.as_ptr()) }));
        // SAFETY: just attached, of type T
        unsafe { &mut *new }.downcast_mut::<T>().expect("the workspace has the type it was created with")
    }

    /// Returns the workspace of type `T` of the context, attaching the one created by `create` if the context has no
    /// workspace.
    ///
    /// # Panics
    /// If a workspace of another type is attached (e.g. by another closure of the problem): use one workspace type for
    /// all the closures.
    pub fn workspace_or_insert_with<T: Any>(&mut self, create: impl FnOnce() -> T) -> &mut T {
        if !self.has_workspace() {
            return self.set_workspace(create());
        }
        self.workspace_mut::<T>().unwrap_or_else(|| {
            panic!("the evaluation context has a workspace of another type than {}", std::any::type_name::<T>())
        })
    }

    /// Detaches the workspace of the context and drops it.
    pub fn clear_workspace(&mut self) {
        if let Some(previous) = self.raw_workspace() {
            // SAFETY: valid context; the previous workspace is then owned here
            unsafe {
                ffi::uno_evaluation_context_set_workspace(self.context.as_ptr(), std::ptr::null_mut());
                drop(Box::from_raw(previous.as_ptr()));
            }
        }
    }
}

impl std::fmt::Debug for EvaluationContext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EvaluationContext").field("has_workspace", &self.has_workspace()).finish()
    }
}

// Drops a workspace attached by EvaluationContext::set_workspace.
// SAFETY: "workspace" is a pointer obtained with Box::into_raw on a Box<Workspace>, no longer referred to by Uno
pub(crate) unsafe fn drop_workspace(workspace: *mut c_void) {
    if !workspace.is_null() {
        drop(Box::from_raw(workspace.cast::<Workspace>()));
    }
}
