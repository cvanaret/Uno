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
    model::MOI.ModelLike
    # Uno uses the function types to select its LP, QP, or NLP solver.
    objective_type::Type
    has_nonaffine_constraints::Bool
    variable_primal_start::Vector{Union{Nothing,Float64}}
    ad_backend::MOI.Nonlinear.AbstractAutomaticDifferentiation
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
            MOI.Nonlinear.model(backend),
            MOI.ScalarAffineFunction{Float64},
            false,
            Union{Nothing,Float64}[],
            backend,
            false,
        )
    end
end

MOI.get(::Optimizer, ::MOI.SolverVersion) = UnoSolver.uno_version() |> string

function MOI.empty!(model::Optimizer)
    model.inner = nothing
    model.solver = nothing
    # SKIP: model.name
    model.invalid_model = false
    # SKIP: model.silent
    # SKIP: model.options
    MOI.empty!(model.model)
    model.objective_type = MOI.ScalarAffineFunction{Float64}
    model.has_nonaffine_constraints = false
    empty!(model.variable_primal_start)
    return
end

function MOI.is_empty(model::Optimizer)
    return MOI.is_empty(model.model)
end

function MOI.supports_incremental_interface(model::Optimizer)
    return MOI.supports_incremental_interface(model.model)
end

function MOI.copy_to(model::Optimizer, src::MOI.ModelLike)
    return MOI.Utilities.default_copy_to(model, src)
end

MOI.get(::Optimizer, ::MOI.SolverName) = "Uno"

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
    indices = MOI.add_constrained_variable(model.model, set)
    model.inner = nothing
    model.solver = nothing
    return indices
end

function MOI.supports_constraint(
    model::Optimizer,
    F::Type{<:MOI.AbstractFunction},
    S::Type{<:MOI.AbstractSet},
)
    return MOI.supports_constraint(model.model, F, S)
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
    type = Ref{Cint}(UnoSolver.UNO_OPTION_TYPE_NOT_FOUND)
    if UnoSolver.uno_get_option_type(p.name, type) != UnoSolver.UNO_STATUS_SUCCESS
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

function MOI.get(model::Optimizer, attr::MOI.AbstractModelAttribute)
    return MOI.get(model.model, attr)
end

function MOI.get(model::Optimizer, attr::MOI.ListOfSupportedNonlinearOperators)
    return MOI.get(model.model, attr)
end

function MOI.get(
    model::Optimizer,
    attr::MOI.AbstractConstraintAttribute,
    ci::MOI.ConstraintIndex,
)
    return MOI.get(model.model, attr, ci)
end

function MOI.add_constraint(
    model::Optimizer,
    f::MOI.AbstractFunction,
    set::MOI.AbstractSet,
)
    ci = MOI.add_constraint(model.model, f, set)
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
) where {F,S}
    MOI.set(model.model, attr, ci, set)
    inner = model.inner
    model.inner = nothing
    model.solver = nothing
    # Ordinary bounds can be updated in place. Other sets may change the evaluator.
    if inner !== nothing &&
       set isa Union{MOI.Utilities.ScalarLinearSet{Float64},MOI.Interval{Float64}}
        if F == MOI.VariableIndex
            bounds = MOI.Utilities.variable_bounds(model.model)
            UnoSolver.uno_set_variable_lower_bound(inner, ci.value, bounds.lower[ci.value])
            UnoSolver.uno_set_variable_upper_bound(inner, ci.value, bounds.upper[ci.value])
        else
            bounds = MOI.Interval(set)
            r = MOI.Utilities.rows(model.model, ci)
            UnoSolver.uno_set_constraint_lower_bound(inner, r, bounds.lower)
            UnoSolver.uno_set_constraint_upper_bound(inner, r, bounds.upper)
        end
        model.inner = inner
    end
    return
end

function MOI.set(
    model::Optimizer,
    attr::MOI.ConstraintSet,
    ci::MOI.ConstraintIndex{MOI.VariableIndex,MOI.Parameter{Float64}},
    set::MOI.Parameter{Float64},
)
    MOI.set(model.model, attr, ci, set)
    # the result was computed for another value of the parameter: it is invalidated. The C model (inner) is kept: the
    # parameter values are read from model.model by the evaluator
    model.solver = nothing
    return
end

function MOI.delete(model::Optimizer, ci::MOI.ConstraintIndex{MOI.VariableIndex})
    MOI.delete(model.model, ci)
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
    x = MOI.get(model, MOI.ConstraintPrimal(attr.result_index), ci)
    λ = MOI.get(model, MOI.LagrangeMultiplier(attr.result_index), ci)
    s = MOI.get(model.model, MOI.ConstraintSet(), ci)
    J = zeros(length(s.jacobian_structure))
    s.eval_jacobian(J, x)
    dual = zeros(MOI.dimension(s))
    for ((row, col), J_rc) in zip(s.jacobian_structure, J)
        dual[col] += λ[row] * J_rc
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
    return Float64[
        -UnoSolver.uno_get_constraint_dual_solution_component(model.solver, r)
        for r in MOI.Utilities.rows(model.model, ci)
    ]
end

### UserDefinedFunction

function MOI.supports(model::Optimizer, attr::MOI.UserDefinedFunction)
    return MOI.supports(model.model, attr)
end

function MOI.set(model::Optimizer, attr::MOI.UserDefinedFunction, args)
    MOI.set(model.model, attr, args)
    return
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

### ObjectiveSense

MOI.supports(model::Optimizer, attr::MOI.ObjectiveSense) = MOI.supports(model.model, attr)

function MOI.set(
    model::Optimizer,
    attr::MOI.ObjectiveSense,
    sense::MOI.OptimizationSense,
)
    MOI.set(model.model, attr, sense)
    model.inner = nothing
    model.solver = nothing
    return
end

### ObjectiveFunction

function MOI.get(model::Optimizer, ::MOI.ObjectiveFunctionType)
    return model.objective_type
end

function MOI.supports(
    model::Optimizer,
    attr::MOI.ObjectiveFunction{<:MOI.AbstractScalarFunction},
)
    return MOI.supports(model.model, attr)
end

function MOI.set(
    model::Optimizer,
    attr::MOI.ObjectiveFunction{F},
    func::F,
) where {F<:MOI.AbstractScalarFunction}
    MOI.set(model.model, attr, func)
    model.objective_type = F
    model.inner = nothing
    model.solver = nothing
    return
end

function MOI.Utilities.constraint_bounds(model::Optimizer)
    return MOI.Utilities.constraint_bounds(model.model)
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
        if !MOI.is_empty(model.model)
            error(
                "The automatic-differentiation backend must be set before " *
                "adding model data.",
            )
        end
        model.model = new_model
    end
    model.inner = nothing
    model.solver = nothing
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
    evaluator = MOI.Nonlinear.Evaluator(model.model, model.ad_backend, vars)
    bounds = MOI.Utilities.constraint_bounds(model.model)
    has_constraints = !isempty(bounds.lower)
    features = MOI.features_available(evaluator)
    has_hessian = :Hess in features
    has_jacobian_operator = has_constraints && :JacVec in features
    has_hessian_operator = :HessVec in features
    init_feat = [:Grad]
    if has_constraints
        push!(init_feat, :Jac)
    end
    if has_hessian
        push!(init_feat, :Hess)
    end
    if has_jacobian_operator
        push!(init_feat, :JacVec)
    end
    if has_hessian_operator
        push!(init_feat, :HessVec)
    end
    MOI.initialize(evaluator, init_feat)

    jacobian = has_constraints ? MOI.jacobian_structure(evaluator) : Tuple{Int,Int}[]
    hessian = has_hessian ? MOI.hessian_lagrangian_structure(evaluator) : Tuple{Int,Int}[]
    if has_hessian && isempty(hessian)
        problem_type = "LP"
    elseif !model.has_nonaffine_constraints &&
           model.objective_type <: MOI.ScalarQuadraticFunction
        problem_type = "QP"
    elseif !model.has_nonaffine_constraints &&
           model.objective_type <: Union{MOI.VariableIndex,MOI.ScalarAffineFunction}
        problem_type = "LP"
    else
        problem_type = "NLP"
    end

    variables = MOI.Utilities.variable_bounds(model.model)
    # the callbacks receive the evaluation context last (not used by the MOI evaluator)
    moi_objective(d, x, _) = MOI.eval_objective(d, x)
    moi_constraints(d, c, x, _) = MOI.eval_constraint(d, c, x)
    moi_gradient(d, g, x, _) = MOI.eval_objective_gradient(d, g, x)
    moi_jacobian(d, J, x, _) = MOI.eval_constraint_jacobian(d, J, x)
    moi_hessian(d, H, x, μ, σ, _) = MOI.eval_hessian_lagrangian(d, H, x, σ, μ)
    moi_jprod(d, y, x, v, _) = MOI.eval_constraint_jacobian_product(d, y, x, v)
    moi_jtprod(d, y, x, v, _) = MOI.eval_constraint_jacobian_transpose_product(d, y, x, v)
    moi_hprod(d, y, x, σ, μ, v, _) = MOI.eval_hessian_lagrangian_product(d, y, x, v, σ, μ)
    model.inner = UnoSolver.uno_model(
        problem_type,
        true,  # The MOI evaluator already applies the objective sense.
        length(vars),
        length(bounds.lower),
        variables.lower,
        variables.upper,
        bounds.lower,
        bounds.upper,
        Cint[i for (i, _) in jacobian],
        Cint[j for (_, j) in jacobian],
        length(jacobian),
        Cint[i for (i, _) in hessian],
        Cint[j for (_, j) in hessian],
        length(hessian),
        moi_objective,
        moi_constraints,
        moi_gradient,
        moi_jacobian,
        has_hessian ? moi_hessian : nothing,
        has_jacobian_operator ? moi_jprod : nothing,
        has_jacobian_operator ? moi_jtprod : nothing,
        has_hessian_operator ? moi_hprod : nothing,
        evaluator,
        'L',
        1,
        nothing,
        nothing,
        model.name,
    )
    return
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

    inner = model.inner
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

    for (i, start) in enumerate(MOI.Nonlinear.constraint_dual_starts(model.model))
        UnoSolver.uno_set_initial_dual_iterate_component(inner, i, something(start, 0.0))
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
    if !isempty(g)
        MOI.eval_constraint(model.inner.user_model, g, x)
    end

    variables = MOI.Utilities.variable_bounds(model.model)
    x_L, x_U = variables.lower, variables.upper
    bounds = MOI.Utilities.constraint_bounds(model)
    g_L, g_U = bounds.lower, bounds.upper
    m, n = length(g_L), length(x)
    # the tolerances used by the solve (defaults, preset and user options)
    tol = UnoSolver.uno_get_solver_double_option(model.solver, "primal_tolerance")
    if all(x_L[i] - tol <= x[i] <= x_U[i] + tol for i in 1:n) &&
       all(g_L[i] - tol <= g[i] <= g_U[i] + tol for i in 1:m)
        return MOI.FEASIBLE_POINT
    end
    atol = max(tol, UnoSolver.uno_get_solver_double_option(model.solver, "acceptable_tolerance"))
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
    return MOI.get(model.model, MOI.ObjectiveSense()) == MOI.MAX_SENSE ? -obj_val : obj_val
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
    ci::MOI.ConstraintIndex{<:MOI.AbstractScalarFunction},
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    # Alexis -- revisit this code when we know how to handle the workspace
    # model.inner.g[MOI.Utilities.rows(model.model, ci)]
    x = Vector{Float64}(undef, model.inner.nvar)
    UnoSolver.uno_get_primal_solution(model.solver, x)
    g = Vector{Float64}(undef, model.inner.ncon)
    MOI.eval_constraint(model.inner.user_model, g, x)
    return g[MOI.Utilities.rows(model.model, ci)]
end

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintPrimal,
    ci::MOI.ConstraintIndex{MOI.VariableIndex},
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    return MOI.get(model, MOI.VariablePrimal(attr.result_index), MOI.VariableIndex(ci.value))
end

### MOI.ConstraintDual

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintDual,
    ci::MOI.ConstraintIndex{<:MOI.AbstractScalarFunction},
)
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    λ = UnoSolver.uno_get_constraint_dual_solution_component(model.solver, MOI.Utilities.rows(model.model, ci))
    return -λ
end

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintDual,
    ci::MOI.ConstraintIndex{MOI.VariableIndex},
)
    return MOI.get_fallback(model, attr, ci)
end

_reduced_cost_to_dual(::Type{S}, rc) where {S} = rc
_reduced_cost_to_dual(::Type{MOI.GreaterThan{Float64}}, rc) = max(0.0, rc)
_reduced_cost_to_dual(::Type{MOI.LessThan{Float64}}, rc) = min(0.0, rc)

function MOI.get(
    model::Optimizer,
    attr::MOI.ConstraintDual,
    ci::MOI.ConstraintIndex{MOI.VariableIndex,S},
) where {S<:Union{MOI.Utilities.ScalarLinearSet{Float64},MOI.Interval{Float64}}}
    MOI.check_result_index_bounds(model, attr)
    MOI.throw_if_not_valid(model, ci)
    xL_i = UnoSolver.uno_get_lower_bound_dual_solution_component(model.solver, ci.value)
    xU_i = UnoSolver.uno_get_upper_bound_dual_solution_component(model.solver, ci.value)
    return _reduced_cost_to_dual(S, -(xL_i + xU_i))
end
