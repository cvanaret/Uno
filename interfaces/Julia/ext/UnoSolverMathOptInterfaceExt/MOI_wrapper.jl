# Copyright (c) 2013: Iain Dunning, Miles Lubin, and contributors
# 2025: Adapted for UnoSolver.jl by Alexis Montoison and Charlie Vanaret
#
# Use of this source code is governed by an MIT-style license that can be found
# in the LICENSE.md file or at https://opensource.org/licenses/MIT.


"""
    Optimizer()

Create a new Uno optimizer. The default automatic-differentiation backend is
`MOI.Nonlinear.SparseReverseMode()`. Set `MOI.AutomaticDifferentiationBackend()`
before adding model data if the new backend uses a different model type.
"""
mutable struct Optimizer <: MOI.AbstractOptimizer
    inner::Union{Nothing,UnoSolver.Model}
    solver::Union{Nothing,UnoSolver.Solver}
    name::String
    invalid_model::Bool
    silent::Bool
    options::Dict{String,Any}
    sense::MOI.OptimizationSense
    model::MOI.ModelLike
    objective_type::Type
    has_nonaffine_constraints::Bool
    variable_primal_start::Vector{Union{Nothing,Float64}}
    nlp_data::MOI.NLPBlockData
    # Parameters, user-defined operators and scalar nonlinear constraints
    # cannot be combined with a legacy NLPBlock.
    has_nonlinear_data::Bool
    nlp_dual_start::Union{Nothing,Vector{Float64}}
    # The evaluator of `model`, rebuilt in `_setup_model`.
    evaluator::Union{Nothing,MOI.AbstractNLPEvaluator}
    ad_backend::MOI.Nonlinear.AbstractAutomaticDifferentiation
    jrows::Vector{Cint}
    jcols::Vector{Cint}
    hrows::Vector{Cint}
    hcols::Vector{Cint}
    needs_new_inner::Bool
    hess_available::Bool
    jprod_available::Bool
    jtprod_available::Bool
    hprod_available::Bool
    problem_type::String
    # true only after MOI.optimize!, false whenever an option is set: MOI.get(model, MOI.RawOptimizerAttribute(name))
    # then returns the values used by the optimization (stored in model.solver)
    options_consistent_with_solve::Bool

    function Optimizer(; kwargs...)
        option_dict = Dict{String,Any}()
        for (name, value) in kwargs
            option_dict[name |> string] = value
        end
        backend = MOI.Nonlinear.SparseReverseMode()
        return new(
            nothing,
            nothing,
            "",
            false,
            false,
            option_dict,
            MOI.FEASIBILITY_SENSE,
            MOI.Nonlinear.model(backend),
            MOI.ScalarAffineFunction{Float64},
            false,
            Union{Nothing,Float64}[],
            MOI.NLPBlockData([], _EmptyNLPEvaluator(), false),
            false,
            nothing,
            nothing,
            backend,
            Cint[],
            Cint[],
            Cint[],
            Cint[],
            true,
            false,
            false,
            false,
            false,
            "",
            false,
        )
    end
end

const _SETS = Union{
    MOI.GreaterThan{Float64},
    MOI.LessThan{Float64},
    MOI.EqualTo{Float64},
    MOI.Interval{Float64},
}

const _FUNCTIONS = Union{
    MOI.ScalarAffineFunction{Float64},
    MOI.ScalarQuadraticFunction{Float64},
    MOI.ScalarNonlinearFunction,
}

MOI.get(::Optimizer, ::MOI.SolverVersion) = UnoSolver.uno_version() |> string

# A legacy block with no constraints only needs to implement objective
# derivatives. Supply its empty Jacobian when composing it with other rows.
struct _NoConstraintsEvaluator{E} <: MOI.AbstractNLPEvaluator
    objective::E
end

const _EmptyNLPEvaluator = _NoConstraintsEvaluator{Nothing}
_EmptyNLPEvaluator() = _NoConstraintsEvaluator(nothing)

MOI.features_available(::_EmptyNLPEvaluator) = [:Grad, :Jac, :Hess, :JacVec, :HessVec]
MOI.initialize(::_EmptyNLPEvaluator, ::Vector{Symbol}) = nothing
MOI.hessian_lagrangian_structure(::_EmptyNLPEvaluator) = Tuple{Int,Int}[]
MOI.eval_hessian_lagrangian(::_EmptyNLPEvaluator, H, x, σ, μ) = nothing
function MOI.eval_hessian_lagrangian_product(::_EmptyNLPEvaluator, H, x, v, σ, μ)
    fill!(H, 0.0)
    return
end

function MOI.features_available(d::_NoConstraintsEvaluator)
    return union(MOI.features_available(d.objective), [:Jac, :JacVec])
end

function MOI.initialize(d::_NoConstraintsEvaluator, features::Vector{Symbol})
    return MOI.initialize(d.objective, setdiff(features, [:Jac, :JacVec]))
end

MOI.eval_constraint(::_NoConstraintsEvaluator, g, x) = nothing
MOI.jacobian_structure(::_NoConstraintsEvaluator) = Tuple{Int,Int}[]
MOI.eval_constraint_jacobian(::_NoConstraintsEvaluator, J, x) = nothing
MOI.eval_constraint_jacobian_product(::_NoConstraintsEvaluator, y, x, w) = nothing
function MOI.eval_constraint_jacobian_transpose_product(::_NoConstraintsEvaluator, y, x, w)
    fill!(y, 0.0)
    return
end

function MOI.hessian_lagrangian_structure(d::_NoConstraintsEvaluator)
    return MOI.hessian_lagrangian_structure(d.objective)
end
function MOI.eval_hessian_lagrangian(d::_NoConstraintsEvaluator, H, x, σ, μ)
    return MOI.eval_hessian_lagrangian(d.objective, H, x, σ, μ)
end
function MOI.eval_hessian_lagrangian_product(d::_NoConstraintsEvaluator, H, x, v, σ, μ)
    return MOI.eval_hessian_lagrangian_product(d.objective, H, x, v, σ, μ)
end

function MOI.empty!(model::Optimizer)
    model.inner = nothing
    model.solver = nothing
    # SKIP: model.name
    model.invalid_model = false
    # SKIP: model.silent
    # SKIP: model.options
    model.sense = MOI.FEASIBILITY_SENSE
    model.model = MOI.Nonlinear.model(model.ad_backend)
    model.objective_type = MOI.ScalarAffineFunction{Float64}
    model.has_nonaffine_constraints = false
    empty!(model.variable_primal_start)
    model.nlp_data = MOI.NLPBlockData([], _EmptyNLPEvaluator(), false)
    model.has_nonlinear_data = false
    model.nlp_dual_start = nothing
    model.evaluator = nothing
    # SKIP: model.ad_backend
    model.jrows = Cint[]
    model.jcols = Cint[]
    model.hrows = Cint[]
    model.hcols = Cint[]
    model.needs_new_inner = true
    model.hess_available = false
    model.jprod_available = false
    model.jtprod_available = false
    model.hprod_available = false
    model.problem_type = ""
    return
end

function MOI.is_empty(model::Optimizer)
    return MOI.is_empty(model.model) &&
           isempty(model.variable_primal_start) &&
           !_uses_nlp_block(model) &&
           model.nlp_dual_start === nothing &&
           model.sense == MOI.FEASIBILITY_SENSE &&
           model.inner === nothing
end

MOI.supports_incremental_interface(::Optimizer) = true

function MOI.copy_to(model::Optimizer, src::MOI.ModelLike)
    return MOI.Utilities.default_copy_to(model, src)
end

MOI.get(::Optimizer, ::MOI.SolverName) = "Uno"

_uses_nlp_block(model::Optimizer) = !(model.nlp_data.evaluator isa _EmptyNLPEvaluator)

function _check_no_nlp_block(model)
    if _uses_nlp_block(model)
        error("Cannot mix the new and legacy nonlinear APIs")
    end
    return
end

function MOI.supports_add_constrained_variable(
    model::Optimizer,
    S::Type{MOI.Parameter{Float64}},
)
    return MOI.supports_add_constrained_variable(model.model, S)
end

function MOI.add_constrained_variable(
    model::Optimizer,
    set::MOI.Parameter{Float64},
)
    _check_no_nlp_block(model)
    indices = MOI.add_constrained_variable(model.model, set)
    model.has_nonlinear_data = true
    model.inner = nothing
    model.solver = nothing
    return indices
end

function MOI.supports_constraint(
    model::Optimizer,
    F::Type{<:Union{MOI.VariableIndex,_FUNCTIONS,MOI.VectorOfVariables}},
    S::Type{<:Union{_SETS,MOI.VectorNonlinearOracle{Float64}}},
)
    return MOI.supports_constraint(model.model, F, S)
end

function MOI.get(model::Optimizer, attr::MOI.ListOfConstraintTypesPresent)
    return MOI.get(model.model, attr)
end

### MOI.Name

MOI.supports(::Optimizer, ::MOI.Name) = true

function MOI.set(model::Optimizer, ::MOI.Name, value::String)
    model.name = value
    return
end

MOI.get(model::Optimizer, ::MOI.Name) = model.name

### MOI.Silent

MOI.supports(::Optimizer, ::MOI.Silent) = true

function MOI.set(model::Optimizer, ::MOI.Silent, value)
    model.silent = value
    # the logger option of model.solver no longer corresponds to the model
    model.options_consistent_with_solve = false
    return
end

MOI.get(model::Optimizer, ::MOI.Silent) = model.silent

### MOI.TimeLimitSec

MOI.supports(::Optimizer, ::MOI.TimeLimitSec) = true

function MOI.set(model::Optimizer, ::MOI.TimeLimitSec, value::Real)
    MOI.set(model, MOI.RawOptimizerAttribute("time_limit"), Float64(value))
    return
end

function MOI.set(model::Optimizer, ::MOI.TimeLimitSec, ::Nothing)
    delete!(model.options, "time_limit")
    model.options_consistent_with_solve = false
    return
end

function MOI.get(model::Optimizer, ::MOI.TimeLimitSec)
    return get(model.options, "time_limit", nothing)
end

### MOI.RawOptimizerAttribute

MOI.supports(::Optimizer, ::MOI.RawOptimizerAttribute) = true

function MOI.set(model::Optimizer, p::MOI.RawOptimizerAttribute, value)
    model.options[p.name] = value
    # the options of model.solver no longer correspond to the options of the model
    model.options_consistent_with_solve = false
    # No need to reset model.inner and model.solver, because this gets handled in optimize!.
    return
end

"""
    MOI.get(model::Optimizer, p::MOI.RawOptimizerAttribute)

Return the value of the Uno option `p.name`, or `nothing` if the option has no value (e.g. an option set by the `auto`
preset before the optimization). After `MOI.optimize!`, and until an option is set, this is the value used by the
optimization: this includes the values picked by the `auto` preset for the model and the options overridden by the
solver. Otherwise, this is the value set by the user, then the value that `MOI.optimize!` would use (the logger given
by `MOI.Silent`, the value of the preset, then the default value).
Throw `MOI.GetAttributeNotAllowed` if `p.name` is neither an option of Uno nor set by the user, and an `ErrorException`
if the preset of the model is not valid.
"""
function MOI.get(model::Optimizer, p::MOI.RawOptimizerAttribute)
    # after MOI.optimize!, and until an option is set: the values used by the optimization
    if model.solver !== nothing && model.options_consistent_with_solve
        return _get_uno_option(model.solver, p)
    end
    # the value set by the user (checked by MOI.optimize!)
    if haskey(model.options, p.name)
        return model.options[p.name]
    end
    # the value that MOI.optimize! would use: the logger given by MOI.Silent, the value of the preset, then the default
    # value
    solver = UnoSolver.uno_solver()
    _check_uno_option(solver, p)
    logger = model.silent ? "SILENT" : "INFO"
    UnoSolver.uno_check_option_status(UnoSolver.uno_set_solver_string_option(solver, "logger", logger), "logger", logger)
    if haskey(model.options, "preset")
        preset = model.options["preset"]
        UnoSolver.uno_check_option_status(UnoSolver.uno_set_solver_preset(solver, preset), "preset", preset)
    end
    return UnoSolver.uno_get_solver_option(solver, p.name)
end

# throws MOI.GetAttributeNotAllowed if p.name is not an option of Uno
function _check_uno_option(solver::UnoSolver.Solver, p::MOI.RawOptimizerAttribute)
    type = GC.@preserve solver UnoSolver.uno_get_solver_option_type(solver.c_solver, p.name)
    if type == UnoSolver.UNO_OPTION_TYPE_NOT_FOUND
        msg = "RawOptimizerAttribute with name $(p.name) is not an option of Uno."
        throw(MOI.GetAttributeNotAllowed(p, msg))
    end
    return
end

function _get_uno_option(solver::UnoSolver.Solver, p::MOI.RawOptimizerAttribute)
    _check_uno_option(solver, p)
    return UnoSolver.uno_get_solver_option(solver, p.name)
end

### Variables

"""
    column(x::MOI.VariableIndex)

Return the column associated with a variable.
"""
column(x::MOI.VariableIndex) = x.value

function MOI.add_variable(model::Optimizer)
    x = MOI.add_variable(model.model)
    push!(model.variable_primal_start, nothing)
    model.inner = nothing
    model.solver = nothing
    return x
end

function MOI.is_valid(model::Optimizer, index::Union{MOI.VariableIndex,MOI.ConstraintIndex})
    return MOI.is_valid(model.model, index)
end

function MOI.get(model::Optimizer, attr::MOI.ListOfVariableIndices)
    return MOI.get(model.model, attr)
end

function MOI.get(model::Optimizer, attr::MOI.NumberOfVariables)
    return MOI.get(model.model, attr)
end

function MOI.get(
    model::Optimizer,
    attr::Union{MOI.NumberOfConstraints,MOI.ListOfConstraintIndices},
)
    return MOI.get(model.model, attr)
end

function MOI.get(
    model::Optimizer,
    attr::Union{MOI.ConstraintFunction,MOI.ConstraintSet},
    ci::MOI.ConstraintIndex,
)
    return MOI.get(model.model, attr, ci)
end

function MOI.add_constraint(
    model::Optimizer,
    f::Union{MOI.VariableIndex,_FUNCTIONS,MOI.VectorOfVariables},
    set::Union{_SETS,MOI.VectorNonlinearOracle{Float64}},
)
    if f isa MOI.ScalarNonlinearFunction
        _check_no_nlp_block(model)
    end
    ci = MOI.add_constraint(model.model, f, set)
    model.has_nonlinear_data |= f isa MOI.ScalarNonlinearFunction
    model.has_nonaffine_constraints |= !(f isa Union{MOI.VariableIndex,MOI.ScalarAffineFunction})
    model.inner = nothing
    model.solver = nothing
    return ci
end

function MOI.set(
    model::Optimizer,
    attr::MOI.ConstraintSet,
    ci::MOI.ConstraintIndex{F,S},
    set::S,
) where {F,S<:_SETS}
    MOI.set(model.model, attr, ci, set)
    if model.inner !== nothing && !model.needs_new_inner
        if F == MOI.VariableIndex
            bounds = MOI.Utilities.variable_bounds(model.model)
            UnoSolver.uno_set_variable_lower_bound(model.inner, ci.value, bounds.lower[ci.value])
            UnoSolver.uno_set_variable_upper_bound(model.inner, ci.value, bounds.upper[ci.value])
        else
            bounds = MOI.Interval(set)
            r = MOI.Utilities.rows(model.model, ci)
            UnoSolver.uno_set_constraint_lower_bound(model.inner, r, bounds.lower)
            UnoSolver.uno_set_constraint_upper_bound(model.inner, r, bounds.upper)
        end
    end
    model.solver = nothing
    return
end

function MOI.set(
    model::Optimizer,
    attr::MOI.ConstraintSet,
    ci::MOI.ConstraintIndex{MOI.VariableIndex,MOI.Parameter{Float64}},
    set::MOI.Parameter{Float64},
)
    MOI.set(model.model, attr, ci, set)
    return
end

function MOI.delete(model::Optimizer, ci::MOI.ConstraintIndex{MOI.VariableIndex,<:_SETS})
    if model.model isa MOI.Nonlinear.ModelWithQuad
        MOI.delete(model.model.variables, ci)
    else
        MOI.delete(model.model, ci)
    end
    model.inner = nothing
    model.solver = nothing
    return
end

function MOI.supports(
    model::Optimizer,
    attr::Union{MOI.ConstraintDualStart,MOI.LagrangeMultiplierStart},
    CI::Type{<:MOI.ConstraintIndex},
)
    return MOI.supports(model.model, attr, CI)
end

function MOI.get(
    model::Optimizer,
    attr::Union{MOI.ConstraintDualStart,MOI.LagrangeMultiplierStart},
    ci::MOI.ConstraintIndex,
)
    MOI.throw_if_not_valid(model, ci)
    return MOI.get(model.model, attr, ci)
end

function MOI.set(
    model::Optimizer,
    attr::Union{MOI.ConstraintDualStart,MOI.LagrangeMultiplierStart},
    ci::MOI.ConstraintIndex,
    value,
)
    MOI.throw_if_not_valid(model, ci)
    MOI.set(model.model, attr, ci, value)
    return
end

### Vector nonlinear oracles

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintPrimal,
    ci::MOI.ConstraintIndex{F,S},
) where {F<:MOI.VectorOfVariables,S<:MOI.VectorNonlinearOracle{Float64}}
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    f = MOI.get(model.model, MOI.ConstraintFunction(), ci)
    return MOI.get.(model, MOI.VariablePrimal(attr.result_index), f.variables)
end

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintDual,
    ci::MOI.ConstraintIndex{F,S},
) where {F<:MOI.VectorOfVariables,S<:MOI.VectorNonlinearOracle{Float64}}
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    f = MOI.get(model.model, MOI.ConstraintFunction(), ci)
    s = MOI.get(model.model, MOI.ConstraintSet(), ci)
    J = zeros(length(s.jacobian_structure))
    x = [MOI.get(model, MOI.VariablePrimal(), xi) for xi in f.variables]
    s.eval_jacobian(J, x)
    λ = Float64[
        UnoSolver.uno_get_constraint_dual_solution_component(model.solver, r)
        for r in MOI.Utilities.rows(model.model, ci)
    ]
    dual = zeros(MOI.dimension(s))
    sign = _dual_multiplier(model)
    for ((row, col), J_rc) in zip(s.jacobian_structure, J)
        dual[col] += sign * λ[row] * J_rc
    end
    return dual
end

function MOI.get(
    model::Optimizer,
    attr::MOI.LagrangeMultiplier,
    ci::MOI.ConstraintIndex{F,S},
) where {F<:MOI.VectorOfVariables,S<:MOI.VectorNonlinearOracle{Float64}}
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    λ = Float64[
        UnoSolver.uno_get_constraint_dual_solution_component(model.solver, r)
        for r in MOI.Utilities.rows(model.model, ci)
    ]
    return _dual_multiplier(model) * λ
end

### UserDefinedFunction

function MOI.supports(model::Optimizer, attr::MOI.UserDefinedFunction)
    return MOI.supports(model.model, attr)
end

function MOI.set(model::Optimizer, attr::MOI.UserDefinedFunction, args)
    _check_no_nlp_block(model)
    MOI.set(model.model, attr, args)
    model.has_nonlinear_data = true
    return
end

### ListOfSupportedNonlinearOperators

function MOI.get(model::Optimizer, attr::MOI.ListOfSupportedNonlinearOperators)
    _check_no_nlp_block(model)
    return MOI.get(model.model, attr)
end

function _is_parameter(model::Optimizer, x::MOI.VariableIndex)
    ci = MOI.ConstraintIndex{MOI.VariableIndex,MOI.Parameter{Float64}}(x.value)
    return MOI.is_valid(model.model, ci)
end

### MOI.VariablePrimalStart

function MOI.supports(
    ::Optimizer,
    ::MOI.VariablePrimalStart,
    ::Type{MOI.VariableIndex},
)
    return true
end

function MOI.get(
    model::Optimizer,
    attr::MOI.VariablePrimalStart,
    vi::MOI.VariableIndex,
)
    if _is_parameter(model, vi)
        throw(MOI.GetAttributeNotAllowed(attr, "Variable is a Parameter"))
    end
    MOI.throw_if_not_valid(model, vi)
    return model.variable_primal_start[column(vi)]
end

function MOI.set(
    model::Optimizer,
    attr::MOI.VariablePrimalStart,
    vi::MOI.VariableIndex,
    value::Union{Real,Nothing},
)
    if _is_parameter(model, vi)
        throw(MOI.SetAttributeNotAllowed(attr, "Variable is a Parameter"))
    end
    MOI.throw_if_not_valid(model, vi)
    model.variable_primal_start[column(vi)] = value
    # No need to reset model.inner and model.solver, because this gets handled in optimize!.
    return
end

### MOI.ConstraintDualStart

_dual_start(::Optimizer, ::Nothing, ::Int = 1) = 0.0

function _dual_start(model::Optimizer, value::Real, scale::Int = 1)
    return _dual_multiplier(model) * value * scale
end

### MOI.NLPBlockDualStart

function MOI.supports(model::Optimizer, ::Union{MOI.NLPBlock,MOI.NLPBlockDualStart})
    # A legacy evaluator can supply the rows after the QP and oracle layers.
    return model.model isa MOI.Nonlinear.ModelWithQuad{Float64,<:MOI.Nonlinear.ModelWithOracles}
end

function MOI.set(
    model::Optimizer,
    attr::MOI.NLPBlockDualStart,
    values::Union{Nothing,Vector},
)
    if !MOI.supports(model, attr)
        throw(MOI.UnsupportedAttribute(attr))
    end
    model.nlp_dual_start = values
    # No need to reset model.inner and model.solver, because this gets handled in optimize!.
    return
end

MOI.get(model::Optimizer, ::MOI.NLPBlockDualStart) = model.nlp_dual_start

### MOI.NLPBlock

# Expose the scalar nonlinear block of the built-in evaluator after a solve.
_scalar_nlp_block(d::MOI.Nonlinear.EvaluatorWithQuad) = _scalar_nlp_block(d.inner)
_scalar_nlp_block(d::MOI.Nonlinear.EvaluatorWithOracles) = _scalar_nlp_block(d.inner)
_scalar_nlp_block(d::MOI.AbstractNLPEvaluator) = MOI.NLPBlockData(d)

function MOI.get(model::Optimizer, attr::MOI.NLPBlock)
    if !MOI.supports(model, attr)
        throw(MOI.UnsupportedAttribute(attr))
    end
    if _uses_nlp_block(model) || model.inner === nothing
        return model.nlp_data
    end
    return _scalar_nlp_block(model.evaluator)
end

function MOI.set(model::Optimizer, attr::MOI.NLPBlock, nlp_data::MOI.NLPBlockData)
    if !MOI.supports(model, attr)
        throw(MOI.UnsupportedAttribute(attr))
    end
    if model.has_nonlinear_data || model.objective_type == MOI.ScalarNonlinearFunction
        error("Cannot mix the new and legacy nonlinear APIs")
    end
    model.nlp_data = nlp_data
    model.inner = nothing
    model.solver = nothing
    return
end

### ObjectiveSense

MOI.supports(::Optimizer, ::MOI.ObjectiveSense) = true

function MOI.set(
    model::Optimizer,
    ::MOI.ObjectiveSense,
    sense::MOI.OptimizationSense,
)
    model.sense = sense
    model.needs_new_inner = true
    model.solver = nothing
    return
end

MOI.get(model::Optimizer, ::MOI.ObjectiveSense) = model.sense

### ObjectiveFunction

function MOI.get(model::Optimizer, ::MOI.ObjectiveFunctionType)
    return model.objective_type
end

function MOI.supports(
    model::Optimizer,
    attr::MOI.ObjectiveFunction{<:Union{MOI.VariableIndex,_FUNCTIONS}},
)
    return MOI.supports(model.model, attr)
end

function MOI.get(model::Optimizer, attr::MOI.ObjectiveFunction)
    return MOI.get(model.model, attr)
end

function MOI.set(
    model::Optimizer,
    attr::MOI.ObjectiveFunction{F},
    func::F,
) where {F<:Union{MOI.VariableIndex,_FUNCTIONS}}
    if func isa MOI.ScalarNonlinearFunction
        _check_no_nlp_block(model)
    end
    MOI.set(model.model, attr, func)
    model.objective_type = F
    model.inner = nothing
    model.solver = nothing
    return
end

function MOI.eval_objective(model::Optimizer, x)
    if model.sense == MOI.FEASIBILITY_SENSE
        return 0.0
    elseif model.nlp_data.has_objective
        return MOI.eval_objective(model.nlp_data.evaluator, x)::Float64
    end
    return MOI.eval_objective(model.evaluator, x)
end

function MOI.eval_objective_gradient(model::Optimizer, grad, x)
    if model.sense == MOI.FEASIBILITY_SENSE
        grad .= zero(eltype(grad))
    elseif model.nlp_data.has_objective
        MOI.eval_objective_gradient(model.nlp_data.evaluator, grad, x)
    else
        MOI.eval_objective_gradient(model.evaluator, grad, x)
    end
    return
end

function MOI.Utilities.constraint_bounds(model::Optimizer)
    bounds = MOI.Utilities.constraint_bounds(model.model)
    if !_uses_nlp_block(model)
        return bounds
    end
    legacy = model.nlp_data.constraint_bounds
    return MOI.Utilities.Hyperrectangle(
        vcat(bounds.lower, getfield.(legacy, :lower)),
        vcat(bounds.upper, getfield.(legacy, :upper)),
    )
end

function MOI.eval_constraint(model::Optimizer, g, x)
    return MOI.eval_constraint(model.evaluator, g, x)
end

MOI.jacobian_structure(model::Optimizer) = MOI.jacobian_structure(model.evaluator)

function MOI.eval_constraint_jacobian(model::Optimizer, values, x)
    return MOI.eval_constraint_jacobian(model.evaluator, values, x)
end

function MOI.hessian_lagrangian_structure(model::Optimizer)
    return MOI.hessian_lagrangian_structure(model.evaluator)
end

function MOI.eval_hessian_lagrangian(model::Optimizer, H, x, σ, μ)
    σ = model.sense == MOI.FEASIBILITY_SENSE ? 0.0 : σ
    return MOI.eval_hessian_lagrangian(model.evaluator, H, x, σ, μ)
end

function MOI.eval_constraint_jacobian_product(model::Optimizer, y, x, w)
    return MOI.eval_constraint_jacobian_product(model.evaluator, y, x, w)
end

function MOI.eval_constraint_jacobian_transpose_product(model::Optimizer, y, x, w)
    return MOI.eval_constraint_jacobian_transpose_product(model.evaluator, y, x, w)
end

function MOI.eval_hessian_lagrangian_product(model::Optimizer, H, x, v, σ, μ)
    σ = model.sense == MOI.FEASIBILITY_SENSE ? 0.0 : σ
    return MOI.eval_hessian_lagrangian_product(model.evaluator, H, x, v, σ, μ)
end

### MOI.AutomaticDifferentiationBackend

MOI.supports(::Optimizer, ::MOI.AutomaticDifferentiationBackend) = true

function MOI.get(model::Optimizer, ::MOI.AutomaticDifferentiationBackend)
    return model.ad_backend
end

function MOI.set(
    model::Optimizer,
    ::MOI.AutomaticDifferentiationBackend,
    backend::MOI.Nonlinear.AbstractAutomaticDifferentiation,
)
    new_model = MOI.Nonlinear.model(backend)
    # Keep the existing data when the two backends use the same model type.
    if typeof(new_model) != typeof(model.model)
        if !MOI.is_empty(model)
            error(
                "The automatic-differentiation backend must be set before " *
                "adding model data.",
            )
        end
        model.model = new_model
    end
    model.inner = nothing
    model.solver = nothing
    model.evaluator = nothing
    model.ad_backend = backend
    return
end

### MOI.optimize!

function _setup_model(model::Optimizer)
    vars = filter(
        x -> !_is_parameter(model, x),
        MOI.get(model.model, MOI.ListOfVariableIndices()),
    )
    model.invalid_model = isempty(vars)
    if model.invalid_model
        return
    end
    # Uno applies the objective sense in its C interface. Ask the evaluator
    # for derivatives of the original objective, including for maximization.
    MOI.set(model.model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    if _uses_nlp_block(model)
        block = model.nlp_data
        evaluator = block.evaluator
        if isempty(block.constraint_bounds)
            evaluator = _NoConstraintsEvaluator(evaluator)
        end
        inner = MOI.Nonlinear.EvaluatorWithOracles(
            model.model.inner,
            evaluator,
            vars,
        )
        model.evaluator = MOI.Nonlinear.EvaluatorWithQuad(model.model, inner)
    else
        model.evaluator = MOI.Nonlinear.Evaluator(model.model, model.ad_backend, vars)
    end
    features = MOI.features_available(model.evaluator)
    has_hessian = :Hess in features
    has_jacobian_operator = :JacVec in features
    has_hessian_operator = :HessVec in features
    init_feat = [:Grad]
    if has_hessian
        push!(init_feat, :Hess)
    end
    if has_hessian_operator
        push!(init_feat, :HessVec)
    end
    if !isempty(MOI.Utilities.constraint_bounds(model).lower)
        push!(init_feat, :Jac)
    end
    if has_jacobian_operator
        push!(init_feat, :JacVec)
    end
    MOI.initialize(model.evaluator, init_feat)

    model.hess_available = has_hessian
    model.jprod_available = has_jacobian_operator
    model.jtprod_available = has_jacobian_operator
    model.hprod_available = has_hessian_operator

    jacobian_sparsity = MOI.jacobian_structure(model)
    nnzj = length(jacobian_sparsity)
    jrows = Vector{Cint}(undef, nnzj)
    jcols = Vector{Cint}(undef, nnzj)
    for i in 1:nnzj
        jrows[i], jcols[i] = jacobian_sparsity[i]
    end
    model.jrows = jrows
    model.jcols = jcols

    hessian_sparsity = has_hessian ? MOI.hessian_lagrangian_structure(model) : Tuple{Int,Int}[]
    nnzh = length(hessian_sparsity)
    hrows = Vector{Cint}(undef, nnzh)
    hcols = Vector{Cint}(undef, nnzh)
    for i in 1:nnzh
        hrows[i], hcols[i] = hessian_sparsity[i]
    end
    model.hrows = hrows
    model.hcols = hcols

    if has_hessian && nnzh == 0
        model.problem_type = "LP"
    elseif model.has_nonaffine_constraints || model.objective_type == MOI.ScalarNonlinearFunction ||
           model.nlp_data.has_objective || !isempty(model.nlp_data.constraint_bounds)
        model.problem_type = "NLP"
    elseif model.objective_type == MOI.ScalarQuadraticFunction{Float64}
        model.problem_type = "QP"
    else
        model.problem_type = "LP"
    end
    model.needs_new_inner = true
    return
end

function _setup_inner(model::Optimizer)::UnoSolver.Model
    if !model.needs_new_inner
        return model.inner
    end
    bounds = MOI.Utilities.constraint_bounds(model)
    g_L, g_U = bounds.lower, bounds.upper
    variables = MOI.Utilities.variable_bounds(model.model)
    nvar = length(variables.lower)
    ncon = length(g_L)
    nnzj = length(model.jrows)
    nnzh = length(model.hrows)

    moi_objective(model, x) = MOI.eval_objective(model, x)
    moi_objective_gradient(model, g, x) = MOI.eval_objective_gradient(model, g, x)
    moi_constraints(model, c, x) = MOI.eval_constraint(model, c, x)
    moi_jacobian(model, jvals, x) = MOI.eval_constraint_jacobian(model, jvals, x)
    moi_lagrangian_hessian(model, hvals, x, multipliers, objective_multiplier) = MOI.eval_hessian_lagrangian(model, hvals, x, objective_multiplier, multipliers)
    moi_jacobian_operator(model, Jv, x, v, new_x) = MOI.eval_constraint_jacobian_product(model, Jv, x, v)
    moi_jacobian_transposed_operator(model, Jtv, x, v, new_x) = MOI.eval_constraint_jacobian_transpose_product(model, Jtv, x, v)
    moi_lagrangian_hessian_operator(model, Hv, x, objective_multiplier, multipliers, v, new_x) = MOI.eval_hessian_lagrangian_product(model, Hv, x, v, objective_multiplier, multipliers)

    model.inner = UnoSolver.uno_model(
        model.problem_type,
        model.sense == MOI.MIN_SENSE,
        nvar,
        ncon,
        variables.lower,
        variables.upper,
        g_L,
        g_U,
        model.jrows,
        model.jcols,
        nnzj,
        model.hrows,
        model.hcols,
        nnzh,
        moi_objective,
        moi_constraints,
        moi_objective_gradient,
        moi_jacobian,
        model.hess_available ? moi_lagrangian_hessian : nothing,
        model.jprod_available ? moi_jacobian_operator : nothing,
        model.jtprod_available ? moi_jacobian_transposed_operator : nothing,
        model.hprod_available ? moi_lagrangian_hessian_operator : nothing,
        model,
        'L',
        1,
        nothing,
        nothing,
        model.name,
    )
    model.needs_new_inner = false
    return model.inner
end

function _setup_solver(model::Optimizer)::UnoSolver.Solver
    # We could reuse the C++ workspace in the future
    # model.solver is assigned by optimize! only once the optimization was carried out: if setting an option or the
    # optimization fails, model.solver stays nothing and the attributes report OPTIMIZE_NOT_CALLED instead of querying
    # a result that does not exist
    return UnoSolver.uno_solver()
end

function MOI.optimize!(model::Optimizer)
    if model.inner === nothing
        _setup_model(model)
    end
    if model.invalid_model
        return
    end

    inner = _setup_inner(model)
    # discard the solver of a previous optimize!, whose result no longer corresponds to this optimization
    model.solver = nothing
    solver = _setup_solver(model)

    # The default logger is "INFO".
    logger = model.silent ? "SILENT" : "INFO"
    UnoSolver.uno_check_option_status(UnoSolver.uno_set_solver_string_option(solver, "logger", logger), "logger", logger)

    # If provided, set the preset before any other options.
    if haskey(model.options, "preset")
        preset = model.options["preset"]
        UnoSolver.uno_check_option_status(UnoSolver.uno_set_solver_preset(solver, preset), "preset", preset)
    end

    # Other misc options that over-ride the ones set above.
    for (name, value) in model.options
        (name == "preset") && continue
        if value isa String
            status = UnoSolver.uno_set_solver_string_option(solver, name, value)
        elseif value isa Float64
            status = UnoSolver.uno_set_solver_double_option(solver, name, value)
        elseif value isa Bool
            status = UnoSolver.uno_set_solver_bool_option(solver, name, value)
        elseif value isa Integer
            status = UnoSolver.uno_set_solver_integer_option(solver, name, Cint(value))
        else
            error(
                "Unable to add option `\"$name\"` with the value " *
                "`$value::$(typeof(value))`. The value must be a `::String`, a `::Float64`, an `::Integer`, or a `::Bool`.",
            )
        end
        UnoSolver.uno_check_option_status(status, name, value)
    end

    # Initialize the starting point, projecting variables from 0 onto their
    # bounds if VariablePrimalStart is not provided.
    variables = MOI.Utilities.variable_bounds(model.model)
    for i in 1:length(model.variable_primal_start)
        x0_i = something(
            model.variable_primal_start[i],
            clamp(0.0, variables.lower[i], variables.upper[i]),
        )
        UnoSolver.uno_set_initial_primal_iterate_component(inner, i, x0_i)
    end

    starts = MOI.Nonlinear.constraint_dual_starts(model.model)
    for i in 1:inner.ncon
        start = i <= length(starts) ? starts[i] : nothing
        UnoSolver.uno_set_initial_dual_iterate_component(inner, i, _dual_start(model, start, -1))
    end
    if model.nlp_dual_start !== nothing
        offset = _nlp_dual_offset(model)
        for (i, start) in enumerate(model.nlp_dual_start)
            UnoSolver.uno_set_initial_dual_iterate_component(inner, offset+i, _dual_start(model, start, -1))
        end
    end
    UnoSolver._uno_check_optimize_status(UnoSolver.uno_optimize(solver, inner))
    model.solver = solver
    model.options_consistent_with_solve = true
    return
end

function _status_code_mapping(uno_termination_status::Cint, uno_solution_status::Cint)
    if uno_termination_status == UnoSolver.UNO_OPTIMIZATION_ITERATION_LIMIT
        return (MOI.ITERATION_LIMIT, MOI.UNKNOWN_RESULT_STATUS) # here we could test feasibility
    elseif uno_termination_status == UnoSolver.UNO_OPTIMIZATION_TIME_LIMIT
        return (MOI.TIME_LIMIT, MOI.UNKNOWN_RESULT_STATUS) # here we could test feasibility
    elseif uno_termination_status == UnoSolver.UNO_OPTIMIZATION_EVALUATION_ERROR
        return (MOI.INVALID_MODEL, MOI.UNKNOWN_RESULT_STATUS)
    elseif uno_termination_status == UnoSolver.UNO_OPTIMIZATION_ALGORITHMIC_ERROR
        return (MOI.OTHER_ERROR, MOI.UNKNOWN_RESULT_STATUS)
    elseif uno_termination_status == UnoSolver.UNO_OPTIMIZATION_USER_TERMINATION
        return (MOI.INTERRUPTED, MOI.UNKNOWN_RESULT_STATUS) # here we could test feasibility
    elseif uno_termination_status == UnoSolver.UNO_OPTIMIZATION_USER_INTERRUPTION
        return (MOI.INTERRUPTED, MOI.UNKNOWN_RESULT_STATUS) # here we could test feasibility
    elseif uno_termination_status == UnoSolver.UNO_OPTIMIZATION_STAGNATION
        # no progress before a solution could be certified: the solution status tells whether the point is feasible
        if uno_solution_status == UnoSolver.UNO_SOLUTION_FEASIBLE_SMALL_STEP
            return (MOI.SLOW_PROGRESS, MOI.FEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_INFEASIBLE_SMALL_STEP
            return (MOI.SLOW_PROGRESS, MOI.INFEASIBLE_POINT)
        else
            return (MOI.SLOW_PROGRESS, MOI.UNKNOWN_RESULT_STATUS)
        end
    else # UNO_OPTIMIZATION_SUCCESS
        if uno_solution_status == UnoSolver.UNO_SOLUTION_FEASIBLE_KKT_POINT
            return (MOI.LOCALLY_SOLVED, MOI.FEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_FEASIBLE_FJ_POINT
            return (MOI.LOCALLY_SOLVED, MOI.FEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT
            return (MOI.LOCALLY_INFEASIBLE, MOI.INFEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_FEASIBLE_SMALL_STEP
            return (MOI.SLOW_PROGRESS, MOI.FEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_INFEASIBLE_SMALL_STEP
            return (MOI.SLOW_PROGRESS, MOI.INFEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_DIVERGING_ITERATE
            return (MOI.DUAL_INFEASIBLE, MOI.INFEASIBLE_POINT)
        elseif uno_solution_status == UnoSolver.UNO_SOLUTION_UNBOUNDED_OBJECTIVE
            return (MOI.DUAL_INFEASIBLE, MOI.FEASIBLE_POINT)
        else # UNO_SOLUTION_NOT_OPTIMAL
            return (MOI.SLOW_PROGRESS, MOI.UNKNOWN_RESULT_STATUS) # here we could test feasibility
        end
    end
end

### MOI.ResultCount

# Uno always has an iterate available.
function MOI.get(model::Optimizer, ::MOI.ResultCount)
    return (model.inner !== nothing && model.solver !== nothing) ? 1 : 0
end

### MOI.TerminationStatus

function MOI.get(model::Optimizer, ::MOI.TerminationStatus)
    if model.invalid_model
        return MOI.INVALID_MODEL
    elseif model.inner === nothing || model.solver === nothing
        return MOI.OPTIMIZE_NOT_CALLED
    end
    uno_termination_status = UnoSolver.uno_get_optimization_status(model.solver)
    uno_solution_status = UnoSolver.uno_get_solution_status(model.solver)
    termination_status, _ = _status_code_mapping(uno_termination_status, uno_solution_status)
    return termination_status
end

### MOI.RawStatusString

function MOI.get(model::Optimizer, ::MOI.RawStatusString)
    if model.invalid_model
        return "The model has no variable"
    elseif model.inner === nothing || model.solver === nothing
        return "Optimize not called"
    end
    uno_status = UnoSolver.uno_get_optimization_status(model.solver)
    return string(uno_status)
end

### MOI.PrimalStatus

function _manually_evaluated_primal_status(model::Optimizer)
    # Alexis -- revisit this code when we know how to handle the workspace
    # x, g = model.inner.x, model.inner.g
    x = Vector{Float64}(undef, model.inner.nvar)
    UnoSolver.uno_get_primal_solution(model.solver, x)
    g = Vector{Float64}(undef, model.inner.ncon)
    MOI.eval_constraint(model, g, x)

    variables = MOI.Utilities.variable_bounds(model.model)
    x_L, x_U = variables.lower, variables.upper
    bounds = MOI.Utilities.constraint_bounds(model)
    g_L, g_U = bounds.lower, bounds.upper
    m, n = length(g_L), length(x)
    # 1e-8 is the default primal tolerance
    tol = get(model.options, "primal_tolerance", 1e-8)
    if all(x_L[i] - tol <= x[i] <= x_U[i] + tol for i in 1:n) &&
       all(g_L[i] - tol <= g[i] <= g_U[i] + tol for i in 1:m)
        return MOI.FEASIBLE_POINT
    end
    # 1e-6 is the default acceptable tolerance
    atol = get(model.options, "loose_primal_tolerance", 1e-6)
    if all(x_L[i] - atol <= x[i] <= x_U[i] + atol for i in 1:n) &&
       all(g_L[i] - atol <= g[i] <= g_U[i] + atol for i in 1:m)
        return MOI.NEARLY_FEASIBLE_POINT
    end
    return MOI.INFEASIBLE_POINT
end

function MOI.get(model::Optimizer, attr::MOI.PrimalStatus)
    if !(1 <= attr.result_index <= MOI.get(model, MOI.ResultCount()))
        return MOI.NO_SOLUTION
    end
    uno_termination_status = UnoSolver.uno_get_optimization_status(model.solver)
    uno_solution_status = UnoSolver.uno_get_solution_status(model.solver)
    _, primal_status = _status_code_mapping(uno_termination_status, uno_solution_status)
    if primal_status == MOI.UNKNOWN_RESULT_STATUS
        return _manually_evaluated_primal_status(model)
    end
    return primal_status
end

### MOI.DualStatus

function MOI.get(model::Optimizer, attr::MOI.DualStatus)
    if !(1 <= attr.result_index <= MOI.get(model, MOI.ResultCount()))
        return MOI.NO_SOLUTION
    end
    uno_termination_status = UnoSolver.uno_get_optimization_status(model.solver)
    uno_solution_status = UnoSolver.uno_get_solution_status(model.solver)
    _, dual_status = _status_code_mapping(uno_termination_status, uno_solution_status)
    return dual_status
end

### MOI.SolveTimeSec

MOI.get(model::Optimizer, ::MOI.SolveTimeSec) = isnothing(model.solver) ? NaN : UnoSolver.uno_get_solve_time(model.solver)

### MOI.BarrierIterations

MOI.get(model::Optimizer, ::MOI.BarrierIterations) = isnothing(model.solver) ? 0 : UnoSolver.uno_get_number_iterations(model.solver)

### MOI.ObjectiveValue

function MOI.get(model::Optimizer, attr::MOI.ObjectiveValue)
    MOI.check_result_index_bounds(model, attr)
    obj_val = UnoSolver.uno_get_solution_objective(model.solver)
    return obj_val
end

### MOI.VariablePrimal

function MOI.get(
    model::Optimizer,
    attr::MOI.VariablePrimal,
    vi::MOI.VariableIndex,
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, vi)
    if _is_parameter(model, vi)
        ci = MOI.ConstraintIndex{MOI.VariableIndex,MOI.Parameter{Float64}}(
            vi.value,
        )
        return MOI.get(model.model, MOI.ConstraintSet(), ci).value
    end
    return UnoSolver.uno_get_primal_solution_component(model.solver, column(vi))
end

### MOI.ConstraintPrimal

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintPrimal,
    ci::MOI.ConstraintIndex{<:_FUNCTIONS,<:_SETS},
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    # Alexis -- revisit this code when we know how to handle the workspace
    # model.inner.g[MOI.Utilities.rows(model.model, ci)]
    x = Vector{Float64}(undef, model.inner.nvar)
    UnoSolver.uno_get_primal_solution(model.solver, x)
    g = Vector{Float64}(undef, model.inner.ncon)
    MOI.eval_constraint(model, g, x)
    return g[MOI.Utilities.rows(model.model, ci)]
end

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintPrimal,
    ci::MOI.ConstraintIndex{MOI.VariableIndex,<:_SETS},
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    # Alexis -- revisit this code when we know how to handle the workspace
    # model.inner.x[ci.value]
    x = Vector{Float64}(undef, model.inner.nvar)
    UnoSolver.uno_get_primal_solution(model.solver, x)
    return x[ci.value]
end

### MOI.ConstraintDual

function _dual_multiplier(model::Optimizer)
    multiplier = (model.sense == MOI.MAX_SENSE) ? 1.0 : -1.0
    return multiplier
end

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintDual,
    ci::MOI.ConstraintIndex{<:_FUNCTIONS,<:_SETS},
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    λ = UnoSolver.uno_get_constraint_dual_solution_component(model.solver, MOI.Utilities.rows(model.model, ci))
    return _dual_multiplier(model) * λ
end

_reduced_cost_to_dual(::Type{S}, rc) where {S} = rc
_reduced_cost_to_dual(::Type{MOI.GreaterThan{Float64}}, rc) = max(0.0, rc)
_reduced_cost_to_dual(::Type{MOI.LessThan{Float64}}, rc) = min(0.0, rc)

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintDual,
    ci::MOI.ConstraintIndex{MOI.VariableIndex,S},
) where {S<:_SETS}
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    xL_i = UnoSolver.uno_get_lower_bound_dual_solution_component(model.solver, ci.value)
    xU_i = UnoSolver.uno_get_upper_bound_dual_solution_component(model.solver, ci.value)
    return _reduced_cost_to_dual(S, _dual_multiplier(model) * (xL_i + xU_i))
end

### MOI.NLPBlockDual

function _nlp_dual_offset(model::Optimizer)
    if _uses_nlp_block(model)
        return model.inner.ncon - length(model.nlp_data.constraint_bounds)
    end
    return length(model.model)
end

function MOI.get(model::Optimizer, attr::MOI.NLPBlockDual)
    MOI.check_result_index_bounds(model, attr)
    if !MOI.supports(model, MOI.NLPBlock())
        throw(MOI.GetAttributeNotAllowed(attr))
    end
    s = _dual_multiplier(model)
    return Float64[
        s * UnoSolver.uno_get_constraint_dual_solution_component(model.solver, i)
        for i in (_nlp_dual_offset(model)+1):model.inner.ncon
    ]
end
