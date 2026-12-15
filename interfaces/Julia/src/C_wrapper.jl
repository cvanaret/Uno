# Copyright (c) 2026: Alexis Montoison, Charlie Vanaret, other contributors
#
# Use of this source code is governed by an MIT-style license that can be found
# in the LICENSE file or at https://opensource.org/licenses/MIT.

function uno_version()
    major = Ref{Cint}()
    minor = Ref{Cint}()
    patch = Ref{Cint}()
    uno_get_version(major, minor, patch)
    return VersionNumber(major[], minor[], patch[])
end

"""
    UnoSolver.EvaluationError(message)

Exception thrown by an evaluation callback (objective, constraints, derivatives) to signal that the function cannot be
evaluated at the given point: Uno handles it as an evaluation error (e.g. it backtracks to a closer point). The same
holds for a `DomainError` (e.g. `log(-1.0)`), an `OverflowError` or a `DivideError`. Any other exception stops the
optimization and is rethrown by [`uno_optimize`](@ref).
"""
struct EvaluationError <: Exception
  message::String
end

# exceptions handled by Uno as evaluation errors
_uno_is_evaluation_error(exception) = exception isa Union{EvaluationError, DomainError, OverflowError, DivideError}

"""
    UnoSolver.EvaluationContext

Evaluation context of a point, passed to the evaluation callbacks as their last argument. Uno evaluates the current
and trial iterates in different contexts: the callbacks can keep the quantities computed at a point (e.g. a
simulation, or subexpressions shared by several functions) in `context.workspace` (`nothing` in a new context), and
the evaluation of a trial iterate does not overwrite those of the current iterate. A context is not bound to a point
(it may be reused for another point, and a point copied by Uno may be evaluated in another context): the callbacks
must check whether `x` is new, since the stored quantities are valid only if they were computed at `x`. Uno no longer
uses the context once the optimization is over.
"""
mutable struct EvaluationContext
  workspace::Any
end

# the Julia context attached (as workspace) to a context of Uno, created upon the first evaluation in the context. It
# is rooted in the model until Uno destroys the context
function _uno_context(model, context::Ptr{Cvoid})
  workspace = Ref{Ptr{Cvoid}}(C_NULL)
  uno_evaluation_context_get_workspace(context, workspace)
  if workspace[] == C_NULL
    julia_context = EvaluationContext(nothing)
    pointer = pointer_from_objref(julia_context)
    model.contexts[pointer] = julia_context
    uno_evaluation_context_set_workspace(context, pointer)
    return julia_context
  end
  return unsafe_pointer_to_objref(workspace[])::EvaluationContext
end

# called by Uno when it destroys a context: the Julia context is no longer rooted. No Julia exception may cross the C
# code of Uno (see _uno_callback): an exception is kept in the model (if none was) and rethrown by uno_optimize
function _uno_destroy_context(workspace::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  try
    model = unsafe_pointer_to_objref(user_data)::Model
    try
      delete!(model.contexts, workspace)
    catch exception
      if isnothing(model.callback_error)
        model.callback_error = exception
      end
    end
  catch
    # the model cannot be recovered: nothing can be reported
  end
  return nothing
end

# Runs the body of an evaluation callback called by Uno. No Julia exception may cross the C code of Uno (an exception
# would unwind through C++ frames: undefined behavior that leaves the solver in use and the logger of the thread
# dangling). An evaluation error returns 1 (Uno recovers, e.g. by backtracking); any other exception is kept in the
# model, returns -1 (Uno stops: UNO_OPTIMIZATION_USER_TERMINATION) and is rethrown by uno_optimize
function _uno_callback(evaluate::F, user_data::Ptr{Cvoid}) where {F}
  model = unsafe_pointer_to_objref(user_data)::Model
  try
    evaluate(model)
    return Cint(0)
  catch exception
    _uno_is_evaluation_error(exception) && return Cint(1)
    if isnothing(model.callback_error)
      model.callback_error = exception
    end
    return Cint(-1)
  end
end

function uno_objective(number_variables::Cint, x::Ptr{Float64}, objective_value::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  return _uno_callback(user_data) do model
    _f = model.eval_objective(model.user_model, _x, _uno_context(model, context))::Float64
    unsafe_store!(objective_value, _f)
  end
end

function uno_constraints(number_variables::Cint, number_constraints::Cint, x::Ptr{Float64}, constraint_values::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _c = unsafe_wrap(Array, constraint_values, number_constraints)
  return _uno_callback(user_data) do model
    model.eval_constraints(model.user_model, _c, _x, _uno_context(model, context))
  end
end

function uno_objective_gradient(number_variables::Cint, x::Ptr{Float64}, gradient::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _g = unsafe_wrap(Array, gradient, number_variables)
  return _uno_callback(user_data) do model
    model.eval_gradient(model.user_model, _g, _x, _uno_context(model, context))
  end
end

function uno_jacobian(number_variables::Cint, number_constraints::Cint, number_jacobian_nonzeros::Cint, x::Ptr{Float64}, jacobian_nonzeros::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _jvals = unsafe_wrap(Array, jacobian_nonzeros, number_jacobian_nonzeros)
  return _uno_callback(user_data) do model
    model.eval_jacobian(model.user_model, _jvals, _x, _uno_context(model, context))
  end
end

function uno_lagrangian_hessian(number_variables::Cint, number_constraints::Cint, number_hessian_nonzeros::Cint, x::Ptr{Float64}, objective_multiplier::Float64, multipliers::Ptr{Float64}, hessian_nonzeros::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _multipliers = unsafe_wrap(Array, multipliers, number_constraints)
  _hvals = unsafe_wrap(Array, hessian_nonzeros, number_hessian_nonzeros)
  return _uno_callback(user_data) do model
    model.eval_hessian(model.user_model, _hvals, _x, _multipliers, objective_multiplier, _uno_context(model, context))
  end
end

function uno_jacobian_operator(number_variables::Cint, number_constraints::Cint, x::Ptr{Float64}, vector::Ptr{Float64}, result::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _v = unsafe_wrap(Array, vector, number_variables)
  _Jv = unsafe_wrap(Array, result, number_constraints)
  return _uno_callback(user_data) do model
    model.eval_Jv(model.user_model, _Jv, _x, _v, _uno_context(model, context))
  end
end

function uno_jacobian_transposed_operator(number_variables::Cint, number_constraints::Cint, x::Ptr{Float64}, vector::Ptr{Float64}, result::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _v = unsafe_wrap(Array, vector, number_constraints)
  _Jtv = unsafe_wrap(Array, result, number_variables)
  return _uno_callback(user_data) do model
    model.eval_Jtv(model.user_model, _Jtv, _x, _v, _uno_context(model, context))
  end
end

function uno_lagrangian_hessian_operator(number_variables::Cint, number_constraints::Cint, x::Ptr{Float64}, objective_multiplier::Float64, multipliers::Ptr{Float64}, vector::Ptr{Float64}, result::Ptr{Float64}, context::Ptr{Cvoid}, user_data::Ptr{Cvoid})
  _x = unsafe_wrap(Array, x, number_variables)
  _multipliers = unsafe_wrap(Array, multipliers, number_constraints)
  _v = unsafe_wrap(Array, vector, number_variables)
  _Hv = unsafe_wrap(Array, result, number_variables)
  return _uno_callback(user_data) do model
    model.eval_Hv(model.user_model, _Hv, _x, objective_multiplier, _multipliers, _v, _uno_context(model, context))
  end
end

mutable struct Model{M}
  # Reference to the internal C model of Uno
  c_model::Ptr{Cvoid}
  # Number of variables
  nvar::Int
  # Number of constraints
  ncon::Int
  # Callbacks
  eval_objective::Function
  eval_constraints::Union{Function,Nothing}
  eval_gradient::Function
  eval_jacobian::Union{Function,Nothing}
  eval_hessian::Union{Function,Nothing}
  eval_Jv::Union{Function,Nothing}
  eval_Jtv::Union{Function,Nothing}
  eval_Hv::Union{Function,Nothing}
  # User data
  user_model::M
  # The first exception (other than an evaluation error) thrown by a callback during the optimization, rethrown by
  # uno_optimize
  callback_error::Any
  # The evaluation contexts of the optimization (EvaluationContext), rooted until Uno destroys them
  contexts::Dict{Ptr{Cvoid},EvaluationContext}
end

Base.unsafe_convert(::Type{Ptr{Cvoid}}, model::Model) = model.c_model

# number of native models created by uno_model and not destroyed yet (finalizers may run on any thread)
const _uno_live_models = Threads.Atomic{Int}(0)

"""
    uno_number_live_models()

Return the number of native Uno models created by `uno_model` and not destroyed yet.
"""
uno_number_live_models() = _uno_live_models[]

function uno_destroy_model(model::Model)
  if model.c_model != C_NULL
    uno_destroy_model(model.c_model)
    model.c_model = C_NULL
    Threads.atomic_sub!(_uno_live_models, 1)
  end
end

function uno_set_variables_lower_bounds(model::Model, variables_lower_bounds::Vector{Float64})
  @assert model.nvar == length(variables_lower_bounds)
  GC.@preserve model begin
    flag = uno_set_variables_lower_bounds(model.c_model, variables_lower_bounds)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set variables lower bounds via uno_set_variables_lower_bounds.")
  return
end

function uno_set_variable_lower_bound(model::Model, variable_index::Int, lower_bound::Float64)
  @assert 1 ≤ variable_index ≤ model.nvar
  GC.@preserve model begin
    flag = uno_set_variable_lower_bound(model.c_model, Cint(variable_index), lower_bound)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set variable lower bound via uno_set_variable_lower_bound.")
  return
end

function uno_set_variables_upper_bounds(model::Model, variables_upper_bounds::Vector{Float64})
  @assert model.nvar == length(variables_upper_bounds)
  GC.@preserve model begin
    flag = uno_set_variables_upper_bounds(model.c_model, variables_upper_bounds)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set variables upper bounds via uno_set_variables_upper_bounds.")
  return
end

function uno_set_variable_upper_bound(model::Model, variable_index::Int, upper_bound::Float64)
  @assert 1 ≤ variable_index ≤ model.nvar
  GC.@preserve model begin
    flag = uno_set_variable_upper_bound(model.c_model, Cint(variable_index), upper_bound)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set variable upper bound via uno_set_variable_upper_bound.")
  return
end

function uno_set_constraints_lower_bounds(model::Model, constraints_lower_bounds::Vector{Float64})
  @assert model.ncon == length(constraints_lower_bounds)
  GC.@preserve model begin
    flag = uno_set_constraints_lower_bounds(model.c_model, constraints_lower_bounds)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set constraints lower bounds via uno_set_constraints_lower_bounds.")
  return
end

function uno_set_constraint_lower_bound(model::Model, constraint_index::Int, lower_bound::Float64)
  @assert 1 ≤ constraint_index ≤ model.ncon
  GC.@preserve model begin
    flag = uno_set_constraint_lower_bound(model.c_model, Cint(constraint_index), lower_bound)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set constraint lower bound via uno_set_constraint_lower_bound.")
  return
end

function uno_set_constraints_upper_bounds(model::Model, constraints_upper_bounds::Vector{Float64})
  @assert model.ncon == length(constraints_upper_bounds)
  GC.@preserve model begin
    flag = uno_set_constraints_upper_bounds(model.c_model, constraints_upper_bounds)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set constraints upper bounds via uno_set_constraints_upper_bounds.")
  return
end

function uno_set_constraint_upper_bound(model::Model, constraint_index::Int, upper_bound::Float64)
  @assert 1 ≤ constraint_index ≤ model.ncon
  GC.@preserve model begin
    flag = uno_set_constraint_upper_bound(model.c_model, Cint(constraint_index), upper_bound)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set constraint upper bound via uno_set_constraint_upper_bound.")
  return
end

function uno_set_initial_primal_iterate(model::Model, initial_primal_iterate::Vector{Float64})
  @assert model.nvar == length(initial_primal_iterate)
  GC.@preserve model begin
    flag = uno_set_initial_primal_iterate(model.c_model, initial_primal_iterate)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set initial primal iterate via uno_set_initial_primal_iterate.")
  return
end

function uno_set_initial_primal_iterate_component(model::Model, index::Int, initial_primal_component::Float64)
  @assert 1 ≤ index ≤ model.nvar
  GC.@preserve model begin
    flag = uno_set_initial_primal_iterate_component(model.c_model, Cint(index), initial_primal_component)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set initial primal iterate component via uno_set_initial_primal_iterate_component.")
  return
end

function uno_set_initial_dual_iterate(model::Model, initial_dual_iterate::Vector{Float64})
  @assert model.ncon == length(initial_dual_iterate)
  GC.@preserve model begin
    flag = uno_set_initial_dual_iterate(model.c_model, initial_dual_iterate)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set initial dual iterate via uno_set_initial_dual_iterate.")
  return
end

function uno_set_initial_dual_iterate_component(model::Model, index::Int, initial_dual_component::Float64)
  @assert 1 ≤ index ≤ model.ncon
  GC.@preserve model begin
    flag = uno_set_initial_dual_iterate_component(model.c_model, Cint(index), initial_dual_component)
  end
  flag == UNO_STATUS_SUCCESS || error("Failed to set initial dual iterate component via uno_set_initial_dual_iterate_component.")
  return
end

# the problem type of the C API: "LP" for linear problem, "QP" for quadratic problem, "NLP" for nonlinear problem
function _uno_problem_type(problem_type::AbstractString)
  problem_type == "LP" && return UNO_PROBLEM_LINEAR
  problem_type == "QP" && return UNO_PROBLEM_QUADRATIC
  problem_type == "NLP" && return UNO_PROBLEM_NONLINEAR
  throw(ArgumentError("The problem type must be \"LP\", \"QP\" or \"NLP\" (got \"$problem_type\")."))
end

function uno_model(
  problem_type::String,
  minimize::Bool,
  nvar::Int,
  ncon::Int,
  lvar::Vector{Float64},
  uvar::Vector{Float64},
  lcon::Vector{Float64},
  ucon::Vector{Float64},
  jrows::Vector{Cint},
  jcols::Vector{Cint},
  nnzj::Int,
  hrows::Vector{Cint},
  hcols::Vector{Cint},
  nnzh::Int,
  eval_objective::Function,
  eval_constraints::Union{Function,Nothing},
  eval_gradient::Function,
  eval_jacobian::Union{Function,Nothing},
  eval_hessian::Union{Function,Nothing},
  eval_Jv::Union{Function,Nothing},
  eval_Jtv::Union{Function,Nothing},
  eval_Hv::Union{Function,Nothing},
  user_model=nothing,
  hessian_triangle::Char='L',
  lagrangian_sign::Int=1,
  x0::Union{Vector{Float64},Nothing}=nothing,
  y0::Union{Vector{Float64},Nothing}=nothing,
  name::AbstractString="",
)
  @assert nvar == length(lvar) == length(uvar)
  @assert ncon == length(lcon) == length(ucon)
  @assert nnzj == length(jrows) == length(jcols)
  @assert nnzh == length(hrows) == length(hcols)
  @assert isnothing(x0) || nvar == length(x0)
  @assert isnothing(y0) || ncon == length(y0)
  # checked before the C model is created
  ncodeunits(name) <= UNO_MAX_STRING_LENGTH ||
    throw(ArgumentError("The model name has more than $UNO_MAX_STRING_LENGTH characters."))
  occursin('\0', name) && throw(ArgumentError("The model name contains a null character."))

  c_problem_type = _uno_problem_type(problem_type)
  optimization_sense = minimize ? UNO_MINIMIZE : UNO_MAXIMIZE

  base_indexing = UNO_ONE_BASED_INDEXING  # Fortran-style indexing
  c_model_ref = Ref{Ptr{Cvoid}}(C_NULL)
  status = uno_create_model(c_problem_type, Cint(nvar), lvar, uvar, base_indexing, c_model_ref)
  status == UNO_STATUS_SUCCESS || error("Failed to construct the Uno model ($(uno_status_string(status))).")
  c_model = c_model_ref[]
  Threads.atomic_add!(_uno_live_models, 1)
  model = Model(c_model, nvar, ncon, eval_objective, eval_constraints, eval_gradient,
                eval_jacobian, eval_hessian, eval_Jv, eval_Jtv, eval_Hv, user_model, nothing,
                Dict{Ptr{Cvoid},EvaluationContext}())
  # the Julia model owns the C model from now on: it is destroyed by the finalizer, or immediately if the construction
  # fails below
  finalizer(uno_destroy_model, model)
  try
    _uno_configure_model(model, c_model, name, optimization_sense, ncon, lcon, ucon, jrows, jcols, nnzj,
                         hrows, hcols, nnzh, eval_constraints, eval_jacobian, eval_hessian, eval_Jv, eval_Jtv, eval_Hv,
                         hessian_triangle, lagrangian_sign, x0, y0)
  catch
    uno_destroy_model(model)
    rethrow()
  end
  return model
end

# sets the name, the callbacks, the derivatives, the sign convention and the initial point of a newly created C model
function _uno_configure_model(model, c_model, name, optimization_sense, ncon, lcon, ucon, jrows, jcols, nnzj,
                              hrows, hcols, nnzh, eval_constraints, eval_jacobian, eval_hessian, eval_Jv, eval_Jtv,
                              eval_Hv, hessian_triangle, lagrangian_sign, x0, y0)
  if !isempty(name)
    flag = uno_set_model_name(c_model, name)
    flag == UNO_STATUS_SUCCESS || error("Failed to set the model name via uno_set_model_name.")
  end

  user_data = pointer_from_objref(model)::Ptr{Cvoid}
  flag = uno_set_user_data(c_model, user_data)
  flag == UNO_STATUS_SUCCESS || error("Failed to set user data via uno_set_user_data.")

  destroy_context_c = @cfunction(_uno_destroy_context, Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}))
  flag = uno_set_evaluation_workspace_destructor(c_model, destroy_context_c)
  flag == UNO_STATUS_SUCCESS || error("Failed to set the workspace destructor via uno_set_evaluation_workspace_destructor.")

  eval_objective_c = @cfunction(uno_objective, Cint, (Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
  eval_gradient_c = @cfunction(uno_objective_gradient, Cint, (Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
  flag = uno_set_objective(c_model, optimization_sense, eval_objective_c, eval_gradient_c)
  flag == UNO_STATUS_SUCCESS || error("Failed to set objective and gradient via uno_set_objective.")

  if !isnothing(eval_hessian)
    eval_hessian_c = @cfunction(uno_lagrangian_hessian, Cint, (Cint, Cint, Cint, Ptr{Float64}, Float64, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
    flag = uno_set_lagrangian_hessian(c_model, Cint(nnzh), Cint(hessian_triangle), hrows, hcols, eval_hessian_c)
    flag == UNO_STATUS_SUCCESS || error("Failed to set Lagrangian Hessian via uno_set_lagrangian_hessian.")
  end

  if !isnothing(eval_Hv)
    eval_Hv_c = @cfunction(uno_lagrangian_hessian_operator, Cint, (Cint, Cint, Ptr{Float64}, Float64, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
    flag = uno_set_lagrangian_hessian_operator(c_model, eval_Hv_c)
    flag == UNO_STATUS_SUCCESS || error("Failed to set Hessian operator via uno_set_lagrangian_hessian_operator.")
  end

  flag = uno_set_lagrangian_sign_convention(c_model, Cint(lagrangian_sign))
  flag == UNO_STATUS_SUCCESS || error("Failed to set Lagrangian sign convention via uno_set_lagrangian_sign_convention.")

  if ncon > 0
    @assert !isnothing(eval_constraints) && !isnothing(eval_jacobian)
    eval_constraints_c = @cfunction(uno_constraints, Cint, (Cint, Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
    eval_jacobian_c = @cfunction(uno_jacobian, Cint, (Cint, Cint, Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
    flag = uno_set_constraints(c_model, Cint(ncon), eval_constraints_c, lcon, ucon, Cint(nnzj), jrows, jcols, eval_jacobian_c)
    flag == UNO_STATUS_SUCCESS || error("Failed to set constraints and Jacobian via uno_set_constraints.")

    if !isnothing(eval_Jv)
      eval_Jv_c = @cfunction(uno_jacobian_operator, Cint, (Cint, Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
      flag = uno_set_jacobian_operator(c_model, eval_Jv_c)
      flag == UNO_STATUS_SUCCESS || error("Failed to set Jacobian operator via uno_set_jacobian_operator.")
    end

    if !isnothing(eval_Jtv)
      eval_Jtv_c = @cfunction(uno_jacobian_transposed_operator, Cint, (Cint, Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Cvoid}, Ptr{Cvoid}))
      flag = uno_set_jacobian_transposed_operator(c_model, eval_Jtv_c)
      flag == UNO_STATUS_SUCCESS || error("Failed to set transposed Jacobian operator via uno_set_jacobian_transposed_operator.")
    end

    if !isnothing(y0)
      flag = uno_set_initial_dual_iterate(c_model, y0)
      flag == UNO_STATUS_SUCCESS || error("Failed to set the initial dual iterate via uno_set_initial_dual_iterate.")
    end
  end

  if !isnothing(x0)
    flag = uno_set_initial_primal_iterate(c_model, x0)
    flag == UNO_STATUS_SUCCESS || error("Failed to set the initial primal iterate via uno_set_initial_primal_iterate.")
  end

  return nothing
end

function uno_model(
  problem_type::String,
  minimize::Bool,
  nvar::Int,
  lvar::Vector{Float64},
  uvar::Vector{Float64},
  hrows::Vector{Cint},
  hcols::Vector{Cint},
  nnzh::Int,
  eval_objective::Function,
  eval_gradient::Function,
  eval_hessian::Union{Function,Nothing},
  eval_Hv::Union{Function,Nothing},
  user_model=nothing,
  hessian_triangle::Char='L',
  lagrangian_sign::Int=1,
  x0::Union{Vector{Float64},Nothing}=nothing,
)
  return uno_model(
    problem_type,
    minimize,
    nvar,
    0,
    lvar,
    uvar,
    Float64[],
    Float64[],
    Cint[],
    Cint[],
    0,
    hrows,
    hcols,
    nnzh,
    eval_objective,
    nothing,
    eval_gradient,
    nothing,
    eval_hessian,
    nothing,
    nothing,
    eval_Hv,
    user_model,
    hessian_triangle,
    lagrangian_sign,
    x0,
    nothing,
  )
end

mutable struct Solver
  # Reference to the internal C solver of Uno
  c_solver::Ptr{Cvoid}
end

Base.unsafe_convert(::Type{Ptr{Cvoid}}, solver::Solver) = solver.c_solver

function uno_destroy_solver(solver::Solver)
  if solver.c_solver != C_NULL
    uno_destroy_solver(solver.c_solver)
    solver.c_solver = C_NULL
  end
end

# value of an option given the status returned by a getter: `nothing` if the option has no value
function _uno_option_value(status::Integer, option_name, value)
  status == UNO_STATUS_SUCCESS && return value
  status == UNO_STATUS_NOT_SET && return nothing
  error("Unable to get the option `\"$option_name\"`: $(uno_status_string(status)).")
end

"""
    uno_get_solver_integer_option(solver::Solver, option_name::String)

Return the value of an integer option, or `nothing` if the option has no value. Throw an `ErrorException` if
the option does not exist or has a different type.
"""
function uno_get_solver_integer_option(solver::Solver, option_name::String)
  value = Ref{Cint}(0)
  status = GC.@preserve solver uno_get_solver_integer_option(solver.c_solver, option_name, value)
  return _uno_option_value(status, option_name, value[])
end

"""
    uno_get_solver_double_option(solver::Solver, option_name::String)

Return the value of a double option, or `nothing` if the option has no value. Throw an `ErrorException` if
the option does not exist or has a different type.
"""
function uno_get_solver_double_option(solver::Solver, option_name::String)
  value = Ref{Cdouble}(0.0)
  status = GC.@preserve solver uno_get_solver_double_option(solver.c_solver, option_name, value)
  return _uno_option_value(status, option_name, value[])
end

"""
    uno_get_solver_bool_option(solver::Solver, option_name::String)

Return the value of a bool option, or `nothing` if the option has no value. Throw an `ErrorException` if the
option does not exist or has a different type.
"""
function uno_get_solver_bool_option(solver::Solver, option_name::String)
  value = Ref{Bool}(false)
  status = GC.@preserve solver uno_get_solver_bool_option(solver.c_solver, option_name, value)
  return _uno_option_value(status, option_name, value[])
end

"""
    uno_get_solver_string_option(solver::Solver, option_name::String)

Return the value of a string option, or `nothing` if the option has no value, e.g. an option set by the `auto`
preset before the solve. After a successful solve, and until the options are modified, the getters return the values
used by the solve (including the values picked by the `auto` preset and the options overridden by the solver). Throw an `ErrorException` if the option does not exist or has a different type.
"""
function uno_get_solver_string_option(solver::Solver, option_name::String)
  value = Ref{Cstring}(C_NULL)
  GC.@preserve solver begin
    status = uno_get_solver_string_option(solver.c_solver, option_name, value)
    # copy the string while the solver is alive
    string_value = (status == UNO_STATUS_SUCCESS) ? unsafe_string(value[]) : ""
  end
  return _uno_option_value(status, option_name, string_value)
end

"""
    uno_get_solver_option(solver::Solver, option_name::String)

Return the value of an option of any type, or `nothing` if the option has no value. Throw an `ErrorException`
if the option does not exist.
"""
function uno_get_solver_option(solver::Solver, option_name::String)
  type_ref = Ref{Cint}(UNO_OPTION_TYPE_NOT_FOUND)
  status = uno_get_option_type(option_name, type_ref)
  status == UNO_STATUS_SUCCESS ||
    error("Unable to get the option `\"$option_name\"`: $(uno_status_string(status)).")
  type = type_ref[]
  type == UNO_OPTION_TYPE_INTEGER && return uno_get_solver_integer_option(solver, option_name)
  type == UNO_OPTION_TYPE_DOUBLE && return uno_get_solver_double_option(solver, option_name)
  type == UNO_OPTION_TYPE_BOOL && return uno_get_solver_bool_option(solver, option_name)
  type == UNO_OPTION_TYPE_STRING && return uno_get_solver_string_option(solver, option_name)
  error("Unable to get the option `\"$option_name\"`: $(uno_status_string(UNO_STATUS_NOT_FOUND)).")
end

"""
    uno_options()

Return the Uno options as a vector of `option_name => option_type` pairs, sorted by name. The type is the Julia type of
the values of the option: `Cint`, `Cdouble`, `Bool` or `String` (the types returned by the option getters).

```julia
for (option_name, option_type) in uno_options()
  println(option_name, ": ", option_type)
end
option_types = Dict(uno_options())  # option name => type
```
"""
function uno_options()
  number_options = uno_get_number_options()
  options = Vector{Pair{String,DataType}}(undef, number_options)
  option_name = Ref{Cstring}(C_NULL)
  option_type = Ref{Cint}(UNO_OPTION_TYPE_NOT_FOUND)
  for index in 1:number_options
    status = uno_get_option(Cint(index - 1), option_name, option_type)
    status == UNO_STATUS_SUCCESS || error("Unable to get the option $(index - 1): $(uno_status_string(status)).")
    type = option_type[] == UNO_OPTION_TYPE_INTEGER ? Cint :
           option_type[] == UNO_OPTION_TYPE_DOUBLE ? Cdouble :
           option_type[] == UNO_OPTION_TYPE_BOOL ? Bool : String
    options[index] = unsafe_string(option_name[]) => type
  end
  return options
end

"""
    uno_status_string(status::Integer)

Return the description of a status code returned by the functions of the C API (`uno_status_message`).
"""
uno_status_string(status::Integer) = unsafe_string(uno_status_message(Cint(status)))

function _uno_check_result_status(status::Integer, function_name)
  status == UNO_STATUS_SUCCESS && return nothing
  error("$function_name failed: $(uno_status_string(status)).")
end

"""
    uno_optimize(solver, model)

Solve the model with the solver, and return a status code (`UNO_STATUS_SUCCESS` if the optimization was carried
out; see [`uno_status_string`](@ref)).

An exception thrown by an evaluation callback is an evaluation error (Uno recovers, e.g. by backtracking) if it is a
[`UnoSolver.EvaluationError`](@ref), a `DomainError`, an `OverflowError` or a `DivideError`. Any other exception (e.g.
an `InterruptException`) stops the optimization, and is rethrown by `uno_optimize` once Uno has returned.
"""
function uno_optimize(solver, model)
  model isa Model && (model.callback_error = nothing)
  # the logger of Uno (its level and its stream) is set per OS thread for the duration of the optimization: the task must
  # not migrate to another thread meanwhile (e.g. when a callback yields), otherwise the rest of the optimization would
  # use the logger of the other thread, and the original thread would keep the stream of the solver
  task = current_task()
  sticky = task.sticky
  task.sticky = true
  status = try
    _uno_optimize(solver, model)
  finally
    task.sticky = sticky
  end
  # an exception thrown by a callback, which stopped the optimization
  if model isa Model && !isnothing(model.callback_error)
    exception = model.callback_error
    model.callback_error = nothing
    throw(exception)
  end
  return status
end

# throws an error if uno_optimize could not carry out the optimization
function _uno_check_optimize_status(status::Integer)
  status == UNO_STATUS_SUCCESS && return nothing
  error("Uno could not optimize the model: $(uno_status_string(status)).")
end

"""
    uno_has_result(solver::Solver)

Return whether the result of an optimization is available: `false` before the first optimization, or if the last call
to `uno_optimize` did not return `UNO_STATUS_SUCCESS`.
"""
function uno_has_result(solver::Solver)
  optimization_status = Ref{Cint}(0)
  status = GC.@preserve solver uno_get_optimization_status(solver.c_solver, optimization_status)
  return status == UNO_STATUS_SUCCESS
end

function uno_get_method_description(solver::Solver)
  method_description = Ref{Cstring}(C_NULL)
  GC.@preserve solver begin
    status = uno_get_method_description(solver.c_solver, method_description)
    _uno_check_result_status(status, "uno_get_method_description")
    # copy the string while the solver is alive
    description = unsafe_string(method_description[])
  end
  return description
end

# getters of the result of the last optimization: they return the value, and throw an ErrorException if the result is
# not available
for (getter, T) in ((:uno_get_optimization_status, Cint), (:uno_get_solution_status, Cint),
                    (:uno_get_solution_objective, Cdouble), (:uno_get_solution_primal_feasibility, Cdouble),
                    (:uno_get_solution_stationarity, Cdouble), (:uno_get_solution_complementarity, Cdouble),
                    (:uno_get_number_iterations, Cint), (:uno_get_solve_time, Cdouble),
                    (:uno_get_number_objective_evaluations, Cint), (:uno_get_number_constraint_evaluations, Cint),
                    (:uno_get_number_objective_gradient_evaluations, Cint), (:uno_get_number_jacobian_evaluations, Cint),
                    (:uno_get_number_hessian_evaluations, Cint), (:uno_get_number_subproblems_solved, Cint),
                    (:uno_get_solution_number_variables, Cint), (:uno_get_solution_number_constraints, Cint))
  @eval function $getter(solver::Solver)
    value = Ref{$T}()
    status = GC.@preserve solver $getter(solver.c_solver, value)
    _uno_check_result_status(status, $(string(getter)))
    return value[]
  end
end

# components of the solution (the index follows the base indexing of the model)
for getter in (:uno_get_primal_solution_component, :uno_get_constraint_dual_solution_component,
               :uno_get_lower_bound_dual_solution_component, :uno_get_upper_bound_dual_solution_component)
  @eval function $getter(solver::Solver, index::Integer)
    value = Ref{Cdouble}()
    status = GC.@preserve solver $getter(solver.c_solver, Cint(index), value)
    _uno_check_result_status(status, $(string(getter)))
    return value[]
  end
end

# vectors of the solution, copied into "values", whose length must be the dimension of the result (number of variables
# or number of constraints of the solved model): a mismatch throws a DimensionMismatch before anything is copied
for (getter, dimension) in ((:uno_get_primal_solution, :uno_get_solution_number_variables),
                            (:uno_get_constraint_dual_solution, :uno_get_solution_number_constraints),
                            (:uno_get_lower_bound_dual_solution, :uno_get_solution_number_variables),
                            (:uno_get_upper_bound_dual_solution, :uno_get_solution_number_variables),
                            (:uno_get_solution_constraints, :uno_get_solution_number_constraints))
  @eval function $getter(solver::Solver, values::Vector{Float64})
    expected_length = $dimension(solver)
    length(values) == expected_length || throw(DimensionMismatch(string($(string(getter)), ": the vector has length ",
      length(values), ", the result has dimension ", expected_length, ".")))
    status = GC.@preserve solver values $getter(solver.c_solver, Cint(length(values)), values)
    _uno_check_result_status(status, $(string(getter)))
    return values
  end
end

"""
    uno_check_option_status(status::Integer, option_name, option_value)

Throw an `ErrorException` if `status`, returned when setting the option `option_name` to `option_value`, is not
`UNO_STATUS_SUCCESS`.
"""
function uno_check_option_status(status::Integer, option_name, option_value)
  status == UNO_STATUS_SUCCESS && return nothing
  value = option_value isa AbstractString ? _uno_abbreviate(option_value) : option_value
  error("Unable to set the option `\"$(_uno_abbreviate(string(option_name)))\"` to `$(repr(value))`: " *
    "$(uno_status_string(status)).")
end

# a string in an error message: it may be arbitrarily long, so only its beginning is shown
_uno_abbreviate(s::AbstractString) = ncodeunits(s) <= 64 ? s : string(first(s, 64), "... (", ncodeunits(s), " bytes)")

function uno_solver(; kwargs...)
  c_solver_ref = Ref{Ptr{Cvoid}}(C_NULL)
  status = uno_create_solver(c_solver_ref)
  status == UNO_STATUS_SUCCESS || error("Failed to construct the Uno solver ($(uno_status_string(status))).")
  c_solver = c_solver_ref[]
  solver = Solver(c_solver)
  # register the finalizer first: the solver is destroyed even if an option is rejected
  finalizer(uno_destroy_solver, solver)

  # pass options to Uno
  if haskey(kwargs, :preset)
    uno_check_option_status(uno_set_solver_preset(solver, kwargs[:preset]), :preset, kwargs[:preset])
  end
  for (k, v) in kwargs
    (k == :preset) && continue
    if v isa String
      status = uno_set_solver_string_option(c_solver, string(k), v)
    elseif v isa Float64
      status = uno_set_solver_double_option(c_solver, string(k), v)
    elseif v isa Bool
      status = uno_set_solver_bool_option(c_solver, string(k), v)
    elseif v isa Integer
      status = uno_set_solver_integer_option(c_solver, string(k), Cint(v))
    else
      @warn "$k does not seem to be a valid Uno option."
      continue
    end
    uno_check_option_status(status, k, v)
  end
  return solver
end

"""
    UnoExecutionStats{M} <: AbstractExecutionStats

Store the results and statistics returned by Uno once the solver has terminated.
"""
mutable struct UnoExecutionStats{M} <: SolverCore.AbstractExecutionStats
  # Common fields
  status::Symbol
  solution::Vector{Float64}
  objective::Float64
  dual_feas::Float64
  primal_feas::Float64
  multipliers::Vector{Float64}
  multipliers_L::Vector{Float64}
  multipliers_U::Vector{Float64}
  iter::Int
  elapsed_time::Float64

  # Uno-specific fields
  model::Model{M}
  solver::Solver
  complementarity_feas::Float64
  optimization_status::Cint
  solution_status::Cint
  number_subproblem_solved_evaluations::Int
  number_objective_evaluations::Int
  number_constraint_evaluations::Int
  number_objective_gradient_evaluations::Int
  number_jacobian_evaluations::Int
  number_hessian_evaluations::Int
end

function uno_statistics(model::Model, solver::Solver)
  # the arrays are allocated from the dimensions of the result: the solver may have solved another model since
  nvar = uno_get_solution_number_variables(solver)
  ncon = uno_get_solution_number_constraints(solver)
  (nvar, ncon) == (model.nvar, model.ncon) || throw(DimensionMismatch(
    "uno_statistics: the model has $(model.nvar) variables and $(model.ncon) constraints, the result of the solver " *
    "has $(nvar) variables and $(ncon) constraints."))
  solution = uno_get_primal_solution(solver, Vector{Float64}(undef, nvar))
  multipliers = uno_get_constraint_dual_solution(solver, Vector{Float64}(undef, ncon))
  multipliers_L = uno_get_lower_bound_dual_solution(solver, Vector{Float64}(undef, nvar))
  multipliers_U = uno_get_upper_bound_dual_solution(solver, Vector{Float64}(undef, nvar))

  elapsed_time = uno_get_solve_time(solver)
  objective = uno_get_solution_objective(solver)
  primal_feas = uno_get_solution_primal_feasibility(solver)
  dual_feas = uno_get_solution_stationarity(solver)
  complementarity_feas = uno_get_solution_complementarity(solver)

  optimization_status = uno_get_optimization_status(solver)
  solution_status = uno_get_solution_status(solver)
  status = :unknown
  if optimization_status == UNO_OPTIMIZATION_ITERATION_LIMIT
    status = :max_iter
  elseif optimization_status == UNO_OPTIMIZATION_TIME_LIMIT
    status = :max_time
  elseif optimization_status == UNO_OPTIMIZATION_EVALUATION_ERROR
    status = :exception
  elseif optimization_status == UNO_OPTIMIZATION_ALGORITHMIC_ERROR
    status = :exception
  elseif optimization_status == UNO_OPTIMIZATION_USER_TERMINATION
    status = :user
  elseif optimization_status == UNO_OPTIMIZATION_USER_INTERRUPTION
    status = :user
  elseif optimization_status == UNO_OPTIMIZATION_STAGNATION
    # no progress before a solution could be certified (UNO_SOLUTION_FEASIBLE_SMALL_STEP or UNO_SOLUTION_INFEASIBLE_SMALL_STEP)
    status = :small_step
  else
    @assert optimization_status == UNO_OPTIMIZATION_SUCCESS
    if solution_status == UNO_SOLUTION_FEASIBLE_KKT_POINT
      status = :first_order
    elseif solution_status == UNO_SOLUTION_FEASIBLE_FJ_POINT
      status = :first_order
    elseif solution_status == UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT
      status = :infeasible
    elseif solution_status == UNO_SOLUTION_FEASIBLE_SMALL_STEP
      status = :small_step
    elseif solution_status == UNO_SOLUTION_INFEASIBLE_SMALL_STEP
      status = :small_step
    elseif solution_status == UNO_SOLUTION_DIVERGING_ITERATE || solution_status == UNO_SOLUTION_UNBOUNDED_OBJECTIVE
      status = :unbounded
    else
      @assert solution_status == UNO_SOLUTION_NOT_OPTIMAL
    end
  end

  iter = uno_get_number_iterations(solver) |> Int
  number_subproblem_solved_evaluations = uno_get_number_subproblems_solved(solver) |> Int
  number_objective_evaluations = uno_get_number_objective_evaluations(solver) |> Int
  number_constraint_evaluations = uno_get_number_constraint_evaluations(solver) |> Int
  number_objective_gradient_evaluations = uno_get_number_objective_gradient_evaluations(solver) |> Int
  number_jacobian_evaluations = uno_get_number_jacobian_evaluations(solver) |> Int
  number_hessian_evaluations = uno_get_number_hessian_evaluations(solver) |> Int

  stats = UnoExecutionStats(status, solution, objective, dual_feas, primal_feas, multipliers, multipliers_L,
                            multipliers_U, iter, elapsed_time, model, solver, complementarity_feas, optimization_status,
                            solution_status, number_subproblem_solved_evaluations, number_objective_evaluations,
                            number_constraint_evaluations, number_objective_gradient_evaluations,
                            number_jacobian_evaluations, number_hessian_evaluations)
end

function uno(
  problem_type::String,
  minimize::Bool,
  nvar::Int,
  ncon::Int,
  lvar::Vector{Float64},
  uvar::Vector{Float64},
  lcon::Vector{Float64},
  ucon::Vector{Float64},
  jrows::Vector{Cint},
  jcols::Vector{Cint},
  nnzj::Int,
  hrows::Vector{Cint},
  hcols::Vector{Cint},
  nnzh::Int,
  eval_objective::Function,
  eval_constraints::Union{Function,Nothing},
  eval_gradient::Function,
  eval_jacobian::Union{Function,Nothing},
  eval_hessian::Union{Function,Nothing},
  eval_Jv::Union{Function,Nothing},
  eval_Jtv::Union{Function,Nothing},
  eval_Hv::Union{Function,Nothing},
  user_model=nothing,
  hessian_triangle::Char='L',
  lagrangian_sign::Int=1,
  x0::Union{Vector{Float64},Nothing}=nothing,
  y0::Union{Vector{Float64},Nothing}=nothing;
  kwargs...
)
  model = uno_model(problem_type, minimize, nvar, ncon, lvar, uvar, lcon, ucon, jrows,
                    jcols, nnzj, hrows, hcols, nnzh, eval_objective, eval_constraints,
                    eval_gradient, eval_jacobian, eval_hessian, eval_Jv, eval_Jtv,
                    eval_Hv, user_model, hessian_triangle, lagrangian_sign, x0, y0)
  solver = uno_solver(; kwargs...)
  _uno_check_optimize_status(uno_optimize(solver, model))
  stats = uno_statistics(model, solver)
  return stats
end

function uno(
  problem_type::String,
  minimize::Bool,
  nvar::Int,
  lvar::Vector{Float64},
  uvar::Vector{Float64},
  hrows::Vector{Cint},
  hcols::Vector{Cint},
  nnzh::Int,
  eval_objective::Function,
  eval_gradient::Function,
  eval_hessian::Union{Function,Nothing},
  eval_Hv::Union{Function,Nothing},
  user_model=nothing,
  hessian_triangle::Char='L',
  lagrangian_sign::Int=1,
  x0::Union{Vector{Float64},Nothing}=nothing;
  kwargs...
)
  return uno(
    problem_type,
    minimize,
    nvar,
    0,
    lvar,
    uvar,
    Float64[],
    Float64[],
    Cint[],
    Cint[],
    0,
    hrows,
    hcols,
    nnzh,
    eval_objective,
    nothing,
    eval_gradient,
    nothing,
    eval_hessian,
    nothing,
    nothing,
    eval_Hv,
    user_model,
    hessian_triangle,
    lagrangian_sign,
    x0,
    nothing;
    kwargs...
  )
end
