# Copyright (c) 2013: Iain Dunning, Miles Lubin, and contributors
# 2025: Adapted for UnoSolver.jl by Alexis Montoison and Charlie Vanaret
#
# Use of this source code is governed by an MIT-style license that can be found
# in the LICENSE.md file or at https://opensource.org/licenses/MIT.

module TestMOIWrapper

using UnoSolver
using Test

import MathOptInterface as MOI

function runtests(; preset="filtersqp")
    for name in names(@__MODULE__; all = true)
        if startswith("$(name)", "test_")
            @testset "$(name)" begin
                getfield(@__MODULE__, name)(preset=preset)
            end
        end
    end
    return
end

function test_MOI_Test(; preset="filtersqp")
    model = MOI.instantiate(
        () -> UnoSolver.Optimizer(preset=preset);
        with_cache_type = Float64,
        with_bridge_type = Float64,
    )
    MOI.set(model, MOI.Silent(), true)
    
    exclude = Union{Regex,String}[
        # TODO(odow): this seems like a MOI.supports bug
        r"^test_model_ModelFilter_AbstractConstraintAttribute$",
        # These tests hit IterationLimit instead of solving.
        r"^test_constraint_qcp_duplicate_off_diagonal$",
        r"^test_quadratic_constraint_GreaterThan$",
        r"^test_quadratic_constraint_LessThan$",
        r"^test_solve_DualStatus_INFEASIBILITY_CERTIFICATE_Interval_upper$",
        # These tests hit LocallyInfeasible instead of solving
        r"^test_quadratic_SecondOrderCone_basic$",
        r"^test_quadratic_nonconvex_constraint_basic$",
    ]
    # exclude instances where no explicit Hessian is available
    if preset == "ipopt"
        push!(exclude, "hessian_vector_product")
    end
    
    MOI.Test.runtests(
        model,
        MOI.Test.Config(
            atol = 1e-4,
            rtol = 1e-4,
            infeasible_status = MOI.LOCALLY_INFEASIBLE,
            optimal_status = MOI.LOCALLY_SOLVED,
            exclude = Any[
                MOI.ConstraintBasisStatus,
                MOI.DualObjectiveValue,
                MOI.ObjectiveBound,
            ],
        );
        exclude = exclude,
    )
    return
end

function test_Name(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    @test MOI.supports(model, MOI.Name())
    @test MOI.get(model, MOI.Name()) == ""
    MOI.set(model, MOI.Name(), "Model")
    @test MOI.get(model, MOI.Name()) == "Model"
    return
end

function test_ConstraintDualStart(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 2)
    c = MOI.add_constraint(
        model,
        MOI.ScalarAffineFunction(MOI.ScalarAffineTerm.(1.0, x), 0.0),
        MOI.LessThan(1.5),
    )
    @test MOI.supports(model, MOI.ConstraintDualStart(), typeof(c))
    @test MOI.get(model, MOI.ConstraintDualStart(), c) === nothing
    MOI.set(model, MOI.ConstraintDualStart(), c, 2.0)
    @test MOI.get(model, MOI.ConstraintDualStart(), c) == 2.0
    MOI.set(model, MOI.ConstraintDualStart(), c, nothing)
    @test MOI.get(model, MOI.ConstraintDualStart(), c) === nothing
    return
end

function test_ConstraintDualStart_ScalarNonlinearFunction(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 2)
    MOI.add_constraint.(model, x, MOI.Interval(0.0, 0.8))
    f = MOI.ScalarNonlinearFunction(:sin, Any[1.0*x[1]-1.0*x[2]])
    c = MOI.add_constraint(model, f, MOI.EqualTo(0.5))
    g = 1.0 * x[1] + 1.0 * x[2]
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{typeof(g)}(), g)
    @test MOI.supports(model, MOI.ConstraintDualStart(), typeof(c))
    @test MOI.get(model, MOI.ConstraintDualStart(), c) === nothing
    MOI.set(model, MOI.ConstraintDualStart(), c, 1.15)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.ConstraintDualStart(), c) === 1.15
    MOI.set(model, MOI.ConstraintDualStart(), c, nothing)
    @test MOI.get(model, MOI.ConstraintDualStart(), c) === nothing
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    return
end

function test_solve_time(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    MOI.add_variable(model)
    @test isnan(MOI.get(model, MOI.SolveTimeSec()))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.SolveTimeSec()) >= 0.0
    return
end

function test_barrier_iterations(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    f = (x - 1.0)^2 + 2.0 * x + 3.0
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.add_constraint(model, 1.0 * x, MOI.LessThan(0.5))
    @test MOI.get(model, MOI.BarrierIterations()) == 0
    MOI.optimize!(model)
    @test MOI.get(model, MOI.BarrierIterations()) > 0
    return
end

function test_empty_optimize(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    @test MOI.get(model, MOI.RawStatusString()) == "Optimize not called"
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.INVALID_MODEL
    @test MOI.get(model, MOI.DualStatus()) == MOI.NO_SOLUTION
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.NO_SOLUTION
    @test MOI.get(model, MOI.RawStatusString()) == "The model has no variable"
    return
end

"""
    test_get_model()

Test various getters for ConstraintFunction etc. We need this test because the
normal MOI ones require the solver to support VariableName and ConstraintName.
"""
function test_get_model(; preset="filtersqp")
    model = MOI.Utilities.Model{Float64}()
    MOI.Utilities.loadfromstring!(
        model,
        """
        variables: w, x, y, z
        minobjective: 1.0 * x * x + 2.0 * y + 3.0
        w in Interval(-1.0, 1.0)
        x >= 1.0
        y <= 2.0
        z == 3.0
        1.0 * x >= 1.0
        2.0 * y <= 4.0
        3.0 * z == 9.0
        4.0 * w in Interval(-10.1, 11.1)
        1.0 * x * x + x >= 1.0
        2.0 * y * y + y <= 8.0
        3.0 * z * z + z == 27.0
        """,
    )
    uno = UnoSolver.Optimizer(preset=preset)
    index_map = MOI.copy_to(uno, model)
    attr = MOI.ListOfConstraintTypesPresent()
    @test sort(MOI.get(model, attr); by = string) ==
          sort(MOI.get(uno, attr); by = string)
    for (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
        cis = MOI.get(model, MOI.ListOfConstraintIndices{F,S}())
        @test length(cis) == 1
        f_model = MOI.get(model, MOI.ConstraintFunction(), cis[1])
        s_model = MOI.get(model, MOI.ConstraintSet(), cis[1])
        cis = MOI.get(uno, MOI.ListOfConstraintIndices{F,S}())
        @test length(cis) == MOI.get(uno, MOI.NumberOfConstraints{F,S}()) == 1
        f_uno = MOI.get(uno, MOI.ConstraintFunction(), cis[1])
        s_uno = MOI.get(uno, MOI.ConstraintSet(), cis[1])
        @test s_model == s_uno
        if F == MOI.VariableIndex
            @test index_map[f_model] == f_uno
        else
            @test ≈(
                MOI.Utilities.substitute_variables(x -> index_map[x], f_model),
                f_uno,
            )
        end
    end
    F_model = MOI.get(model, MOI.ObjectiveFunctionType())
    F_uno = MOI.get(uno, MOI.ObjectiveFunctionType())
    @test F_model == F_uno
    obj_model = MOI.get(model, MOI.ObjectiveFunction{F_model}())
    obj_uno = MOI.get(uno, MOI.ObjectiveFunction{F_uno}())
    @test ≈(
        MOI.Utilities.substitute_variables(x -> index_map[x], obj_model),
        obj_uno,
    )
    return
end

function test_parameter_number_of_variables(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
    @test MOI.get(model, MOI.NumberOfVariables()) == 2
    return
end

struct _ModelTag <: MOI.AbstractModelAttribute end
struct _ConstraintTag <: MOI.AbstractConstraintAttribute end

MOI.get(::MOI.Nonlinear.Model, ::_ModelTag) = :backend

function MOI.get(model::MOI.Nonlinear.Model, ::_ConstraintTag, ci::MOI.ConstraintIndex)
    return MOI.get(model, MOI.ConstraintSet(), ci)
end

function test_attribute_forwarding(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset = preset)
    x = MOI.add_variable(model)
    f = MOI.ScalarNonlinearFunction(:sin, Any[x])
    set = MOI.GreaterThan(1.0)
    c = MOI.add_constraint(model, f, set)
    @test MOI.get(model, _ModelTag()) == :backend
    @test MOI.get(model, _ConstraintTag(), c) == set
    return
end

function test_parameter_is_valid(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
    @test MOI.is_valid(model, p)
    @test MOI.is_valid(model, ci)
    @test !MOI.is_valid(model, typeof(p)(p.value + 1))
    @test !MOI.is_valid(model, typeof(ci)(ci.value + 1))
    return
end

function test_parameter_list_of_variable_indices(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
    @test MOI.get(model, MOI.ListOfVariableIndices()) == [x, p]
    # Now reversed
    model = UnoSolver.Optimizer(preset=preset)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
    x = MOI.add_variable(model)
    @test MOI.get(model, MOI.ListOfVariableIndices()) == [p, x]
    return
end

function test_scalar_nonlinear_function_is_valid(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    F, S = MOI.ScalarNonlinearFunction, MOI.EqualTo{Float64}
    @test MOI.is_valid(model, MOI.ConstraintIndex{F,S}(1)) == false
    f = MOI.ScalarNonlinearFunction(:sin, Any[x])
    c = MOI.add_constraint(model, f, MOI.EqualTo(0.0))
    @test c isa MOI.ConstraintIndex{F,S}
    @test MOI.is_valid(model, c) == true
    return
end

function test_parameter(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(1.0))
    x = MOI.add_variable(model)
    fi = MOI.ScalarNonlinearFunction(:-, Any[x, p])
    f = MOI.ScalarNonlinearFunction(:^, Any[fi, 2])
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    @test MOI.get(model, MOI.NumberOfVariables()) == 2
    @test MOI.get(model, MOI.ListOfVariableIndices()) == [p, x]
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 1
    @test MOI.get(model, MOI.ConstraintPrimal(), ci) ≈ 1
    @test_throws MOI.GetAttributeNotAllowed MOI.get(model, MOI.ConstraintDual(), ci)
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1
    MOI.set(model, MOI.ConstraintSet(), ci, MOI.Parameter(-2.5))
    # the result of the previous solve is no longer available: it was computed for another value of the parameter
    @test MOI.get(model, MOI.ResultCount()) == 0
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.OPTIMIZE_NOT_CALLED
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.NO_SOLUTION
    MOI.optimize!(model)
    @test MOI.get(model, MOI.ResultCount()) == 1
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ -2.5
    @test MOI.get(model, MOI.ConstraintPrimal(), ci) ≈ -2.5
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ -2.5
    return
end

function test_parameter_replace_parameters(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(1.0))
    x = MOI.add_variable(model)
    t = MOI.add_variable(model)
    lhs = MOI.ScalarNonlinearFunction(
        :+,
        Any[
            x,
            p,
            1.0*x,
            1.0*p,
            1.0*x*x,
            1.0*p*x,
            MOI.ScalarNonlinearFunction(:^, Any[1.0*x-p, 2]),
        ],
    )
    f = MOI.ScalarNonlinearFunction(:-, Any[lhs, t])
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{typeof(t)}(), t)
    MOI.add_constraint(model, f, MOI.LessThan(0.0))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 1.0
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ -0.25
    return
end

function test_parameter_reverse(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(1.0))
    fi = MOI.ScalarNonlinearFunction(:-, Any[x, p])
    f = MOI.ScalarNonlinearFunction(:^, Any[fi, 2])
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    @test MOI.get(model, MOI.NumberOfVariables()) == 2
    @test MOI.get(model, MOI.ListOfVariableIndices()) == [x, p]
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 1
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1
    MOI.set(model, MOI.ConstraintSet(), ci, MOI.Parameter(-2.5))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ -2.5
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ -2.5
    return
end

function test_parameter_scalar_affine_objective(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    p, ci = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    # f = (x - p)^2 + x + p + 1.0
    f = (1.0 * x - 1.0 * p) * (1.0 * x - 1.0 * p) + x + p + 1.0
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1.5
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 2.0
    @test MOI.get(model, MOI.ObjectiveValue()) ≈ (1.5 - 2.0)^2 + 4.5
    MOI.set(model, MOI.ConstraintSet(), ci, MOI.Parameter(2.2))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1.7
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 2.2
    @test MOI.get(model, MOI.ObjectiveValue()) ≈ (1.7 - 2.2)^2 + 4.9
    MOI.add_constraint(model, x, MOI.LessThan(1.5))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1.5
    @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 2.2
    @test MOI.get(model, MOI.ObjectiveValue()) ≈ (1.5 - 2.2)^2 + 4.7
    return
end

# Uno is dead-lock in this test!
# function test_parameter_variable_index_objective(; preset="filtersqp")
#     model = UnoSolver.Optimizer(preset=preset)
#     MOI.set(model, MOI.Silent(), true)
#     x = MOI.add_variable(model)
#     p, ci = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
#     t = MOI.add_variable(model)
#     MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
#     MOI.set(model, MOI.ObjectiveFunction{typeof(t)}(), t)
#     # f = (x - p)^2 + x + p + 1.0
#     f = (1.0 * x - 1.0 * p) * (1.0 * x - 1.0 * p) + x + p + 1.0
#     MOI.add_constraint(model, f - t, MOI.LessThan(0.0))
#     MOI.optimize!(model)
#     @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1.5
#     @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 2.0
#     @test MOI.get(model, MOI.ObjectiveValue()) ≈ (1.5 - 2.0)^2 + 4.5
#     MOI.set(model, MOI.ConstraintSet(), ci, MOI.Parameter(2.2))
#     MOI.optimize!(model)
#     @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 1.7
#     @test MOI.get(model, MOI.VariablePrimal(), p) ≈ 2.2
#     @test MOI.get(model, MOI.ObjectiveValue()) ≈ (1.7 - 2.2)^2 + 4.9
#     return
# end

function test_ListOfSupportedNonlinearOperators(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    ops = MOI.get(model, MOI.ListOfSupportedNonlinearOperators())
    @test ops isa Vector{Symbol}
    @test :|| in ops
    @test :ifelse in ops
    @test :sin in ops
    @test !(:f in ops)
    f(x) = x^2
    MOI.set(model, MOI.UserDefinedFunction(:f, 1), (f,))
    @test :f in MOI.get(model, MOI.ListOfSupportedNonlinearOperators())
    return
end

function test_ad_backend(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    attr = MOI.AutomaticDifferentiationBackend()
    @test MOI.supports(model, attr)
    @test MOI.get(model, attr) == MOI.Nonlinear.SparseReverseMode()
    MOI.optimize!(model)
    @test model.inner isa UnoSolver.Model
    inner_model = model.model
    MOI.set(model, attr, MOI.Nonlinear.ExprGraphOnly())
    @test model.model === inner_model
    @test MOI.get(model, attr) == MOI.Nonlinear.ExprGraphOnly()
    @test model.inner === nothing
    f = MOI.ScalarNonlinearFunction(:^, Any[x, 4])
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    @test_throws ErrorException MOI.optimize!(model)
    return
end

struct _ScalarizeAD <: MOI.Nonlinear.AbstractAutomaticDifferentiation end

function MOI.Nonlinear.model(::_ScalarizeAD)
    inner = MOI.Nonlinear.model(MOI.Nonlinear.SparseReverseMode())
    return MOI.Bridges.Constraint.Scalarize{Float64}(inner)
end

function test_constraint_type_forwarding(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset = preset)
    F, S = MOI.VectorAffineFunction{Float64}, MOI.Nonnegatives
    @test !MOI.supports_constraint(model, F, S)
    MOI.set(model, MOI.AutomaticDifferentiationBackend(), _ScalarizeAD())
    @test MOI.supports_constraint(model, F, S)
    x = MOI.add_variable(model)
    f = MOI.Utilities.vectorize([2.0 * x, -1.0 * x])
    ci = MOI.add_constraint(model, f, S(2))
    @test ci isa MOI.ConstraintIndex{F,S}
    @test MOI.get(model, MOI.ConstraintFunction(), ci) ≈ f
    return
end

struct _CustomAD <: MOI.Nonlinear.AbstractAutomaticDifferentiation end

function MOI.Nonlinear.model(::_CustomAD)
    return MOI.Nonlinear.ModelWithOracles(
        MOI.Nonlinear.ModelWithQuad(MOI.Nonlinear.Model()),
    )
end

function MOI.Nonlinear.Evaluator(
    model::MOI.Nonlinear.Model,
    ::_CustomAD,
    vars::Vector{MOI.VariableIndex},
)
    return MOI.Nonlinear.Evaluator(model, MOI.Nonlinear.SparseReverseMode(), vars)
end

function test_ad_backend_custom_model(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    attr = MOI.AutomaticDifferentiationBackend()
    MOI.set(model, MOI.Silent(), true)
    MOI.set(model, attr, _CustomAD())
    x = MOI.add_variable(model)
    f = MOI.ScalarNonlinearFunction(:^, Any[x, 2])
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    c = MOI.add_constraint(model, 1.0 * x, MOI.GreaterThan(2.0))
    MOI.set(model, attr, _CustomAD())
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.ObjectiveValue()) ≈ 4.0 atol = 1e-5
    @test MOI.get(model, MOI.ConstraintPrimal(), c) ≈ 2.0 atol = 1e-5
    MOI.set(model, MOI.ConstraintSet(), c, MOI.GreaterThan(3.0))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.ConstraintPrimal(), c) ≈ 3.0 atol = 1e-5
    err = ErrorException(
        "The automatic-differentiation backend must be set before " *
        "adding model data.",
    )
    @test_throws err MOI.set(model, attr, MOI.Nonlinear.SparseReverseMode())
    @test MOI.get(model, attr) === _CustomAD()
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 3.0 atol = 1e-5
    MOI.empty!(model)
    @test MOI.is_empty(model)
    @test MOI.get(model, attr) === _CustomAD()
    @test model.model isa MOI.Nonlinear.ModelWithOracles
    MOI.set(model, attr, MOI.Nonlinear.SparseReverseMode())
    @test model.model isa MOI.Nonlinear.ModelWithQuad
    MOI.add_variable(model)
    @test_throws err MOI.set(model, attr, _CustomAD())
    return
end

struct _LowerBound <: MOI.AbstractScalarSet
    lower::Float64
end

const _LowerBoundIndex{F} = MOI.ConstraintIndex{F,_LowerBound}

function _bound_index(ci::_LowerBoundIndex{F}) where {F}
    return MOI.ConstraintIndex{F,MOI.GreaterThan{Float64}}(ci.value)
end

function MOI.supports_constraint(
    model::MOI.Nonlinear.ModelWithOracles,
    F::Type{<:MOI.AbstractScalarFunction},
    ::Type{_LowerBound},
)
    return MOI.supports_constraint(model, F, MOI.GreaterThan{Float64})
end

function MOI.add_constraint(
    model::MOI.Nonlinear.ModelWithOracles,
    f::F,
    set::_LowerBound,
) where {F<:MOI.AbstractScalarFunction}
    ci = MOI.add_constraint(model, f, MOI.GreaterThan(set.lower))
    return _LowerBoundIndex{F}(ci.value)
end

function MOI.is_valid(model::MOI.Nonlinear.ModelWithOracles, ci::_LowerBoundIndex)
    return MOI.is_valid(model, _bound_index(ci))
end

function MOI.Utilities.rows(model::MOI.Nonlinear.ModelWithOracles, ci::_LowerBoundIndex)
    return MOI.Utilities.rows(model, _bound_index(ci))
end

function MOI.set(
    model::MOI.Nonlinear.ModelWithOracles,
    attr::MOI.ConstraintSet,
    ci::_LowerBoundIndex,
    set::_LowerBound,
)
    return MOI.set(model, attr, _bound_index(ci), MOI.GreaterThan(set.lower))
end

function MOI.delete(model::MOI.Nonlinear.ModelWithOracles, ci::_LowerBoundIndex{MOI.VariableIndex})
    return MOI.delete(model, _bound_index(ci))
end

function MOI.get(
    ::MOI.Nonlinear.ModelWithOracles,
    ::MOI.ConstraintDual,
    ::_LowerBoundIndex{MOI.VariableIndex},
)
    error("The AD model has no dual solution.")
end

function test_backend_constraint_set(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset = preset)
    MOI.set(model, MOI.Silent(), true)
    MOI.set(model, MOI.AutomaticDifferentiationBackend(), _CustomAD())
    @test MOI.supports_constraint(model, MOI.VariableIndex, _LowerBound)
    @test MOI.supports_constraint(model, MOI.ScalarAffineFunction{Float64}, _LowerBound)
    x = MOI.add_variable(model)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{MOI.VariableIndex}(), x)
    c = MOI.add_constraint(model, 1.0 * x, _LowerBound(1.0))
    bound = MOI.add_constraint(model, x, _LowerBound(2.0))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.ConstraintPrimal(), bound) ≈ 2.0 atol = 1e-5
    @test_throws MOI.GetAttributeNotAllowed{MOI.ConstraintDual} MOI.get(model, MOI.ConstraintDual(), bound)
    MOI.set(model, MOI.ConstraintSet(), c, _LowerBound(3.0))
    @test MOI.get(model, MOI.ResultCount()) == 0
    MOI.optimize!(model)
    @test MOI.get(model, MOI.ConstraintPrimal(), c) ≈ 3.0 atol = 1e-5
    @test MOI.get(model, MOI.ConstraintDual(), c) ≈ 1.0 atol = 1e-5
    MOI.delete(model, bound)
    @test !MOI.is_valid(model, bound)
    @test MOI.get(model, MOI.ResultCount()) == 0
    return
end

function test_unsupported_nlp_block(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset = preset)
    block = MOI.NLPBlockData(MOI.NLPBoundsPair[], MOI.Test.HS071(true), true)
    for backend in (MOI.Nonlinear.SparseReverseMode(), _CustomAD())
        MOI.set(model, MOI.AutomaticDifferentiationBackend(), backend)
        @test !MOI.supports(model, MOI.NLPBlock())
        @test !MOI.supports(model, MOI.NLPBlockDualStart())
        @test_throws MOI.UnsupportedAttribute MOI.set(model, MOI.NLPBlock(), block)
    end
    return
end

function test_ad_backend_unconstrained_objective(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset = preset)
    MOI.set(model, MOI.Silent(), true)
    MOI.set(model, MOI.AutomaticDifferentiationBackend(), _CustomAD())
    x = MOI.add_variable(model)
    f = MOI.ScalarNonlinearFunction(:-, Any[5.0, (x - 3.0)^2])
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 3.0 atol = 1e-5
    @test MOI.get(model, MOI.ObjectiveValue()) ≈ 5.0 atol = 1e-5
    MOI.set(model, MOI.ObjectiveSense(), MOI.FEASIBILITY_SENSE)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.ObjectiveValue()) == 0.0
    return
end

const _CustomModel = MOI.Nonlinear.ModelWithOracles{Float64,<:MOI.Nonlinear.ModelWithQuad}

struct _CustomScalarFunction <: MOI.AbstractScalarFunction
    quadratic::MOI.ScalarQuadraticFunction{Float64}
end

function MOI.supports(::_CustomModel, ::MOI.ObjectiveFunction{_CustomScalarFunction})
    return true
end

function MOI.set(
    model::_CustomModel,
    ::MOI.ObjectiveFunction{_CustomScalarFunction},
    f::_CustomScalarFunction,
)
    return MOI.set(model.inner, MOI.ObjectiveFunction{typeof(f.quadratic)}(), f.quadratic)
end

function MOI.get(model::_CustomModel, ::MOI.ObjectiveFunction{_CustomScalarFunction})
    attr = MOI.ObjectiveFunction{MOI.ScalarQuadraticFunction{Float64}}()
    return _CustomScalarFunction(MOI.get(model.inner, attr))
end

const _CustomFunctionIndex = MOI.ConstraintIndex{_CustomScalarFunction,MOI.LessThan{Float64}}

function _quadratic_index(ci::_CustomFunctionIndex)
    return MOI.ConstraintIndex{MOI.ScalarQuadraticFunction{Float64},MOI.LessThan{Float64}}(ci.value)
end

function MOI.supports_constraint(
    ::_CustomModel,
    ::Type{_CustomScalarFunction},
    ::Type{MOI.LessThan{Float64}},
)
    return true
end

function MOI.add_constraint(model::_CustomModel, f::_CustomScalarFunction, set::MOI.LessThan{Float64})
    ci = MOI.add_constraint(model.inner, f.quadratic, set)
    return _CustomFunctionIndex(ci.value)
end

function MOI.is_valid(model::_CustomModel, ci::_CustomFunctionIndex)
    return MOI.is_valid(model.inner, _quadratic_index(ci))
end

function MOI.Utilities.rows(model::_CustomModel, ci::_CustomFunctionIndex)
    return MOI.Utilities.rows(model, _quadratic_index(ci))
end

function test_backend_scalar_function(; preset = "filtersqp")
    model = UnoSolver.Optimizer(preset = preset)
    MOI.set(model, MOI.Silent(), true)
    F = _CustomScalarFunction
    attr = MOI.ObjectiveFunction{F}()
    @test !MOI.supports(model, attr)
    MOI.set(model, MOI.AutomaticDifferentiationBackend(), _CustomAD())
    @test MOI.supports(model, attr)
    x = MOI.add_variable(model)
    MOI.set(model, MOI.VariablePrimalStart(), x, 0.5)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    f = F((x - 2.0)^2)
    MOI.set(model, attr, f)
    @test MOI.get(model, MOI.ObjectiveFunctionType()) == F
    @test MOI.get(model, attr).quadratic ≈ f.quadratic
    MOI.optimize!(model)
    @test MOI.get(model, MOI.VariablePrimal(), x) ≈ 2.0 atol = 1e-5
    @test MOI.supports_constraint(model, F, MOI.LessThan{Float64})
    ci = MOI.add_constraint(model, F(1.0 * x * x), MOI.LessThan(1.0))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.ConstraintPrimal(), ci) ≈ 1.0 atol = 1e-5
    @test MOI.get(model, MOI.ConstraintDual(), ci) ≈ -1.0 atol = 1e-5
    return
end

function test_nlp_model_objective_function_type(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    f = MOI.ScalarNonlinearFunction(:sqrt, Any[x])
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    F = MOI.get(model, MOI.ObjectiveFunctionType())
    @test F == MOI.ScalarNonlinearFunction
    return
end

function test_nlp_model_set_set(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    f = MOI.ScalarNonlinearFunction(:sqrt, Any[x])
    c = MOI.add_constraint(model, f, MOI.LessThan(2.0))
    @test MOI.get(model, MOI.ConstraintSet(), c) == MOI.LessThan(2.0)
    MOI.set(model, MOI.ConstraintSet(), c, MOI.LessThan(3.0))
    @test MOI.get(model, MOI.ConstraintSet(), c) == MOI.LessThan(3.0)
    return
end

function test_VariablePrimalStart(; preset="filtersqp")
    attr = MOI.VariablePrimalStart()
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    @test MOI.supports(model, attr, typeof(x))
    @test MOI.get(model, attr, x) === nothing
    MOI.set(model, attr, x, 1.0)
    @test MOI.get(model, attr, x) == 1.0
    p, _ = MOI.add_constrained_variable(model, MOI.Parameter(1.0))
    @test_throws(
        MOI.GetAttributeNotAllowed{typeof(attr)},
        MOI.get(model, attr, p),
    )
    @test_throws(
        MOI.SetAttributeNotAllowed{typeof(attr)},
        MOI.set(model, attr, p, 1.0),
    )
    return
end

function test_RawOptimizerAttribute(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    attr = MOI.RawOptimizerAttribute("print_solution")
    # default value
    @test MOI.get(model, attr) === false
    @test MOI.supports(model, attr)
    MOI.set(model, attr, 0)
    @test MOI.get(model, attr) == 0
    # neither an option of Uno nor set by the user
    attr = MOI.RawOptimizerAttribute("max_iteration")
    @test_throws MOI.GetAttributeNotAllowed{typeof(attr)} MOI.get(model, attr)
    return
end

# the value set by the user, then the value of the preset, then the default value. After MOI.optimize!, and until an
# option is set, the value used by the optimization
function test_RawOptimizerAttribute_values(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    relaxation = MOI.RawOptimizerAttribute("constraint_relaxation_strategy")
    # the value set by the user
    @test MOI.get(model, MOI.RawOptimizerAttribute("preset")) == preset
    # the default value
    @test MOI.get(model, MOI.RawOptimizerAttribute("max_iterations")) == 2000
    # the value of the preset. The "auto" preset picks the ingredients only when the model is known
    preset_relaxation = (preset == "auto") ? nothing : "feasibility_restoration"
    @test MOI.get(model, relaxation) == preset_relaxation
    # an unconstrained model: the solver uses no relaxation
    x = MOI.add_variable(model)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    f = MOI.ScalarQuadraticFunction([MOI.ScalarQuadraticTerm(2.0, x, x)], [MOI.ScalarAffineTerm(-2.0, x)], 1.0)
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.optimize!(model)
    @test MOI.get(model, relaxation) == "no_relaxation"
    @test MOI.get(model, MOI.RawOptimizerAttribute("preset")) == preset
    @test MOI.get(model, MOI.RawOptimizerAttribute("logger")) == "SILENT"
    # the "auto" preset picked the ingredients
    @test MOI.get(model, MOI.RawOptimizerAttribute("hessian_model")) isa String
    # setting an option discards the values of the optimization
    MOI.set(model, MOI.RawOptimizerAttribute("max_iterations"), 100)
    @test MOI.get(model, MOI.RawOptimizerAttribute("max_iterations")) == 100
    @test MOI.get(model, relaxation) == preset_relaxation
    # a new optimization
    MOI.optimize!(model)
    @test MOI.get(model, relaxation) == "no_relaxation"
    @test MOI.get(model, MOI.RawOptimizerAttribute("max_iterations")) == 100
    # setting MOI.Silent discards the values of the optimization (the logger option)
    MOI.set(model, MOI.Silent(), false)
    @test MOI.get(model, relaxation) == preset_relaxation
    return
end

# before MOI.optimize!, the logger is the one that MOI.optimize! would use: given by MOI.Silent, unless set by the user
function test_RawOptimizerAttribute_logger(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    logger = MOI.RawOptimizerAttribute("logger")
    @test MOI.get(model, logger) == "INFO"
    MOI.set(model, MOI.Silent(), true)
    @test MOI.get(model, logger) == "SILENT"
    MOI.set(model, logger, "DEBUG")
    @test MOI.get(model, logger) == "DEBUG"
    return
end

# an invalid preset is reported when an option of Uno is read, an unknown option name is reported first
function test_RawOptimizerAttribute_invalid_preset(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset="bogus")
    @test MOI.get(model, MOI.RawOptimizerAttribute("preset")) == "bogus"
    @test_throws ErrorException MOI.get(model, MOI.RawOptimizerAttribute("max_iterations"))
    attr = MOI.RawOptimizerAttribute("max_iteration")
    @test_throws MOI.GetAttributeNotAllowed{typeof(attr)} MOI.get(model, attr)
    return
end

function test_function_type_to_func(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{MOI.VariableIndex}(), x)
    @test MOI.get(model, MOI.ObjectiveFunctionType()) == MOI.VariableIndex
    return
end

function test_error_adding_option(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    name, value = "print_solution", :yes
    MOI.set(model, MOI.RawOptimizerAttribute(name), value)
    @test_throws(
        ErrorException(
            "Unable to add option `\"$name\"` with the value " *
            "`$value::$(typeof(value))`. The value must be a `::String`, a `::Float64`, an `::Integer`, or a `::Bool`.",
        ),
        MOI.optimize!(model),
    )
    _test_no_result(model)
    return
end

# after a failed MOI.optimize!, querying the status must not abort the Julia process (the C API has no result)
function _test_no_result(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.OPTIMIZE_NOT_CALLED
    @test MOI.get(model, MOI.RawStatusString()) == "Optimize not called"
    @test MOI.get(model, MOI.ResultCount()) == 0
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.NO_SOLUTION
    @test MOI.get(model, MOI.DualStatus()) == MOI.NO_SOLUTION
    return
end

# https://github.com/cvanaret/Uno/issues/1070: a typo in an option value used to abort the Julia process
function test_invalid_option_value(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{MOI.VariableIndex}(), x)
    MOI.set(model, MOI.RawOptimizerAttribute("logger"), "SOLENT")
    @test_throws(
        ErrorException(
            "Unable to set the option `\"logger\"` to `\"SOLENT\"`: the value is not valid.",
        ),
        MOI.optimize!(model),
    )
    _test_no_result(model)
    return
end

function test_unknown_option(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{MOI.VariableIndex}(), x)
    MOI.set(model, MOI.RawOptimizerAttribute("max_iteration"), 10)
    @test_throws(
        ErrorException(
            "Unable to set the option `\"max_iteration\"` to `10`: the option does not exist.",
        ),
        MOI.optimize!(model),
    )
    _test_no_result(model)
    return
end

# a failed MOI.optimize! discards the result of a previous successful one
function test_failed_optimize_discards_the_previous_result(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    MOI.add_constraint(model, x, MOI.GreaterThan(1.0))
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{MOI.VariableIndex}(), x)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.ResultCount()) == 1
    MOI.set(model, MOI.RawOptimizerAttribute("logger"), "SOLENT")
    @test_throws ErrorException MOI.optimize!(model)
    _test_no_result(model)
    return
end

function test_scalar_nonlinear_function_attributes(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variable(model)
    F, S = MOI.ScalarNonlinearFunction, MOI.LessThan{Float64}
    @test isempty(MOI.get(model, MOI.ListOfConstraintTypesPresent()))
    @test isempty(MOI.get(model, MOI.ListOfConstraintIndices{F,S}()))
    @test MOI.get(model, MOI.NumberOfConstraints{F,S}()) == 0
    f = MOI.ScalarNonlinearFunction(:log, Any[x])
    c = MOI.add_constraint(model, f, MOI.LessThan(1.0))
    @test MOI.get(model, MOI.ListOfConstraintIndices{F,S}()) == [c]
    @test MOI.get(model, MOI.NumberOfConstraints{F,S}()) == 1
    @test (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
    return
end

function test_vector_nonlinear_oracle_two(; preset="filtersqp")
    set = MOI.VectorNonlinearOracle(;
        dimension = 5,
        l = [0.0, 0.0],
        u = [0.0, 0.0],
        eval_f = (ret, x) -> begin
            ret[1] = x[1]^2 - x[4]
            ret[2] = x[2]^2 + x[3]^3 - x[5]
            return
        end,
        jacobian_structure = [(1, 1), (2, 2), (2, 3), (1, 4), (2, 5)],
        eval_jacobian = (ret, x) -> begin
            ret[1] = 2 * x[1]
            ret[2] = 2 * x[2]
            ret[3] = 3 * x[3]^2
            ret[4] = -1.0
            ret[5] = -1.0
            return
        end,
        hessian_lagrangian_structure = [(1, 1), (2, 2), (3, 3)],
        eval_hessian_lagrangian = (ret, x, u) -> begin
            ret[1] = 2 * u[1]
            ret[2] = 2 * u[2]
            ret[3] = 6 * x[3] * u[2]
            return
        end,
    )
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 3)
    MOI.add_constraints.(model, x, MOI.EqualTo.(1.0:3.0))
    y = MOI.add_variables(model, 2)
    z = MOI.add_variables(model, 2)
    MOI.optimize!(model)
    f_y = MOI.VectorOfVariables([x; y])
    c_y = MOI.add_constraint(model, f_y, set)
    f_z = MOI.VectorOfVariables([reverse(x); z])
    c_z = MOI.add_constraint(model, f_z, set)
    @test MOI.is_valid(model, c_y)
    @test MOI.is_valid(model, c_z)
    F, S = MOI.VectorOfVariables, MOI.VectorNonlinearOracle{Float64}
    @test (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
    @test MOI.get(model, MOI.ListOfConstraintIndices{F,S}()) == [c_y, c_z]
    @test MOI.get(model, MOI.NumberOfConstraints{F,S}()) == 2
    MOI.optimize!(model)
    x_v = MOI.get.(model, MOI.VariablePrimal(), x)
    y_v = MOI.get.(model, MOI.VariablePrimal(), y)
    z_v = MOI.get.(model, MOI.VariablePrimal(), z)
    @test isapprox(y_v, [x_v[1]^2, x_v[2]^2 + x_v[3]^3], atol = 1e-5)
    @test isapprox(z_v, [x_v[3]^2, x_v[2]^2 + x_v[1]^3], atol = 1e-5)
    @test MOI.get(model, MOI.ConstraintPrimal(), c_y) ≈ [x_v; y_v]
    @test MOI.get(model, MOI.ConstraintPrimal(), c_z) ≈ [reverse(x_v); z_v]
    @test MOI.get(model, MOI.ConstraintDual(), c_y) ≈ zeros(5)
    @test MOI.get(model, MOI.ConstraintDual(), c_z) ≈ zeros(5)
    return
end

function test_vector_nonlinear_oracle_optimization(; preset="filtersqp")
    set = MOI.VectorNonlinearOracle(;
        dimension = 4,
        l = [0.0, 0.0],
        u = [0.0, 0.0],
        eval_f = (ret, x) -> begin
            ret[1] = x[1]^2 + x[2]^2 - x[3]
            ret[2] = x[2] - x[1] - x[4]
            return
        end,
        jacobian_structure = [(1, 1), (1, 2), (2, 2), (2, 1), (1, 3), (2, 4)],
        eval_jacobian = (ret, x) -> begin
            ret[1] = 2 * x[1]
            ret[2] = 2 * x[2]
            ret[3] = 1.0
            ret[4] = -1.0
            ret[5] = -1.0
            ret[6] = -1.0
            return
        end,
        hessian_lagrangian_structure = [(1, 1), (2, 2)],
        eval_hessian_lagrangian = (ret, x, u) -> begin
            ret[1] = 2 * u[1]
            ret[2] = 2 * u[1]
            return
        end,
    )
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 4)
    t = MOI.add_variable(model)
    MOI.add_constraint(model, x[1], MOI.GreaterThan(0.1))
    c_x3 = MOI.add_constraint(model, x[3], MOI.LessThan(1.0))
    c_x4 = MOI.add_constraint(model, x[4], MOI.GreaterThan(0.0))
    f = MOI.VectorOfVariables(x)
    c = MOI.add_constraint(model, f, set)
    log_x = MOI.ScalarNonlinearFunction(:log, Any[x[1]])
    log_x_minus_t = MOI.ScalarNonlinearFunction(:-, Any[log_x, t])
    c_snf = MOI.add_constraint(model, log_x_minus_t, MOI.GreaterThan(0.0))
    MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
    F = MOI.ScalarAffineFunction{Float64}
    MOI.set(model, MOI.ObjectiveFunction{F}(), 1.0 * t)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.FEASIBLE_POINT
    @test MOI.get(model, MOI.DualStatus()) == MOI.FEASIBLE_POINT
    atol = 1e-3
    x_sol = MOI.get.(model, MOI.VariablePrimal(), x)
    @test ≈(x_sol, [1 / sqrt(2), 1 / sqrt(2), 1.0, 0.0]; atol)
    @test ≈(MOI.get(model, MOI.VariablePrimal(), t), -log(sqrt(2)); atol)
    c_sol = MOI.get(model, MOI.ConstraintPrimal(), c)
    @test ≈(c_sol, [1 / sqrt(2), 1 / sqrt(2), 1.0, 0.0]; atol)
    c_dual = MOI.get(model, MOI.ConstraintDual(), c)
    @test ≈(c_dual, [-sqrt(2), 0.0, 0.5, -1 / sqrt(2)]; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_x3), -0.5; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_x4), 1 / sqrt(2); atol)
    @test ≈(MOI.get(model, MOI.ConstraintPrimal(), c_snf), 0.0; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_snf), 1.0; atol)
    return
end

function test_vector_nonlinear_oracle_optimization_min_sense(; preset="filtersqp")
    set = MOI.VectorNonlinearOracle(;
        dimension = 4,
        l = [0.0, 0.0],
        u = [0.0, 0.0],
        eval_f = (ret, x) -> begin
            ret[1] = x[1]^2 + x[2]^2 - x[3]
            ret[2] = x[2] - x[1] - x[4]
            return
        end,
        jacobian_structure = [(1, 1), (1, 2), (2, 2), (2, 1), (1, 3), (2, 4)],
        eval_jacobian = (ret, x) -> begin
            ret[1] = 2 * x[1]
            ret[2] = 2 * x[2]
            ret[3] = 1.0
            ret[4] = -1.0
            ret[5] = -1.0
            ret[6] = -1.0
            return
        end,
        hessian_lagrangian_structure = [(1, 1), (2, 2)],
        eval_hessian_lagrangian = (ret, x, u) -> begin
            ret[1] = 2 * u[1]
            ret[2] = 2 * u[1]
            return
        end,
    )
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 4)
    t = MOI.add_variable(model)
    MOI.add_constraint(model, x[1], MOI.GreaterThan(0.1))
    c_x3 = MOI.add_constraint(model, x[3], MOI.LessThan(1.0))
    c_x4 = MOI.add_constraint(model, x[4], MOI.GreaterThan(0.0))
    f = MOI.VectorOfVariables(x)
    c = MOI.add_constraint(model, f, set)
    MOI.supports(model, MOI.LagrangeMultiplierStart(), typeof(c))
    @test MOI.get(model, MOI.LagrangeMultiplierStart(), c) === nothing
    MOI.set(model, MOI.LagrangeMultiplierStart(), c, [-0.5, 0.7])
    @test MOI.get(model, MOI.LagrangeMultiplierStart(), c) == [-0.5, 0.7]
    log_x = MOI.ScalarNonlinearFunction(:log, Any[x[1]])
    log_x_minus_t = MOI.ScalarNonlinearFunction(:-, Any[log_x, t])
    c_snf = MOI.add_constraint(model, log_x_minus_t, MOI.GreaterThan(0.0))
    MOI.set(model, MOI.ConstraintDualStart(), c_snf, 1.0)
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    F = MOI.ScalarAffineFunction{Float64}
    MOI.set(model, MOI.ObjectiveFunction{F}(), -1.0 * t)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.FEASIBLE_POINT
    @test MOI.get(model, MOI.DualStatus()) == MOI.FEASIBLE_POINT
    atol = 1e-3
    x_sol = MOI.get.(model, MOI.VariablePrimal(), x)
    @test ≈(x_sol, [1 / sqrt(2), 1 / sqrt(2), 1.0, 0.0]; atol)
    @test ≈(MOI.get(model, MOI.VariablePrimal(), t), -log(sqrt(2)); atol)
    c_sol = MOI.get(model, MOI.ConstraintPrimal(), c)
    @test ≈(c_sol, [1 / sqrt(2), 1 / sqrt(2), 1.0, 0.0]; atol)
    c_dual = MOI.get(model, MOI.ConstraintDual(), c)
    @test ≈(c_dual, [-sqrt(2), 0.0, 0.5, -1 / sqrt(2)]; atol)
    c_lambda = MOI.get(model, MOI.LagrangeMultiplier(), c)
    @test ≈(c_lambda, [-0.5, 1 / sqrt(2)]; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_x3), -0.5; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_x4), 1 / sqrt(2); atol)
    @test ≈(MOI.get(model, MOI.ConstraintPrimal(), c_snf), 0.0; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_snf), 1.0; atol)
    MOI.set(model, MOI.LagrangeMultiplierStart(), c, nothing)
    @test MOI.get(model, MOI.LagrangeMultiplierStart(), c) === nothing
    return
end

function test_vector_nonlinear_oracle_scalar_nonlinear_equivalent(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 4)
    t = MOI.add_variable(model)
    MOI.add_constraint(model, x[1], MOI.GreaterThan(0.1))
    c_x3 = MOI.add_constraint(model, x[3], MOI.LessThan(1.0))
    c_x4 = MOI.add_constraint(model, x[4], MOI.GreaterThan(0.0))
    f1 = 1.0 * x[1] * x[1] + 1.0 * x[2] * x[2] - 1.0 * x[3]
    c1 = MOI.add_constraint(model, f1, MOI.EqualTo(0.0))
    f2 = 1.0 * x[2] - 1.0 * x[1] - x[4]
    c2 = MOI.add_constraint(model, f2, MOI.EqualTo(0.0))
    log_x = MOI.ScalarNonlinearFunction(:log, Any[x[1]])
    log_x_minus_t = MOI.ScalarNonlinearFunction(:-, Any[log_x, t])
    c_snf = MOI.add_constraint(model, log_x_minus_t, MOI.GreaterThan(0.0))
    MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
    F = MOI.ScalarAffineFunction{Float64}
    MOI.set(model, MOI.ObjectiveFunction{F}(), 1.0 * t)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.FEASIBLE_POINT
    @test MOI.get(model, MOI.DualStatus()) == MOI.FEASIBLE_POINT
    atol = 1e-6
    x_sol = MOI.get.(model, MOI.VariablePrimal(), x)
    @test ≈(x_sol, [1 / sqrt(2), 1 / sqrt(2), 1.0, 0.0]; atol)
    @test ≈(MOI.get(model, MOI.VariablePrimal(), t), -log(sqrt(2)); atol)
    @test ≈(MOI.get(model, MOI.ConstraintPrimal(), c1), 0.0; atol)
    @test ≈(MOI.get(model, MOI.ConstraintPrimal(), c2), 0.0; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c1), -0.5; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c2), 1 / sqrt(2); atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_x3), -0.5; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_x4), 1 / sqrt(2); atol)
    @test ≈(MOI.get(model, MOI.ConstraintPrimal(), c_snf), 0.0; atol)
    @test ≈(MOI.get(model, MOI.ConstraintDual(), c_snf), 1.0; atol)
    return
end

function test_vector_nonlinear_oracle_no_hessian(; preset="filtersqp")
    set = MOI.VectorNonlinearOracle(;
        dimension = 5,
        l = [0.0, 0.0],
        u = [0.0, 0.0],
        eval_f = (ret, x) -> begin
            ret[1] = x[1]^2 - x[4]
            ret[2] = x[2]^2 + x[3]^3 - x[5]
            return
        end,
        jacobian_structure = [(1, 1), (2, 2), (2, 3), (1, 4), (2, 5)],
        eval_jacobian = (ret, x) -> begin
            ret[1] = 2 * x[1]
            ret[2] = 2 * x[2]
            ret[3] = 3 * x[3]^2
            ret[4] = -1.0
            ret[5] = -1.0
            return
        end,
    )
    model = UnoSolver.Optimizer(preset=preset)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 3)
    MOI.add_constraints.(model, x, MOI.EqualTo.(1.0:3.0))
    y = MOI.add_variables(model, 2)
    MOI.add_constraint(model, MOI.VectorOfVariables([x; y]), set)
    MOI.optimize!(model)
    x_v = MOI.get.(model, MOI.VariablePrimal(), x)
    y_v = MOI.get.(model, MOI.VariablePrimal(), y)
    @test isapprox(y_v, [x_v[1]^2, x_v[2]^2 + x_v[3]^3], atol = 1e-5)
    return
end

function test_issue_491(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    x = MOI.add_variables(model, 2)
    g = [MOI.ScalarNonlinearFunction(:log, Any[x[i]]) for i in 1:2]
    c = MOI.add_constraint.(model, g, MOI.LessThan(1.0))
    MOI.set.(model, MOI.ConstraintDualStart(), c, 0.5)
    @test MOI.get.(model, MOI.ConstraintDualStart(), c) == [0.5, 0.5]
    MOI.empty!(model)
    x = MOI.add_variable(model)
    f = MOI.ScalarNonlinearFunction(:log, Any[x])
    c = MOI.add_constraint(model, f, MOI.LessThan(1.0))
    @test MOI.get(model, MOI.ConstraintDualStart(), c) === nothing
    return
end

function test_issue_491_model_example(; preset="filtersqp")
    model = MOI.instantiate(() -> UnoSolver.Optimizer(preset=preset); with_cache_type = Float64)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variables(model, 2)
    MOI.add_constraint.(model, x, MOI.Interval(1.0, 4.0))
    g = [MOI.ScalarNonlinearFunction(:log, Any[x[i]]) for i in 1:2]
    c = MOI.add_constraint.(model, g, MOI.LessThan(1.0))
    MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
    f = 1.0 * x[1] + 1.0 * x[2]
    MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
    MOI.set.(model, MOI.ConstraintDualStart(), c, 0.5)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test ≈(MOI.get.(model, MOI.VariablePrimal(), x), exp.([1, 1]); atol = 1e-6)
    MOI.delete(model, c[1])
    MOI.set(model, MOI.ConstraintDualStart(), c[2], 0.5)
    MOI.optimize!(model)
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.LOCALLY_SOLVED
    @test ≈(MOI.get.(model, MOI.VariablePrimal(), x), [4, exp(1)]; atol = 1e-6)
    return
end

function test_default_objective_function(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    F = MOI.get(model, MOI.ObjectiveFunctionType())
    @test F == MOI.ScalarAffineFunction{Float64}
    f = MOI.get(model, MOI.ObjectiveFunction{F}())
    @test f ≈ zero(F)
    return
end

function test_comprehensive_duals_variable_bounds(; preset="filtersqp")
    model = MOI.instantiate(
        () -> UnoSolver.Optimizer(preset=preset);
        with_cache_type = Float64,
        with_bridge_type = Float64,
    )
    MOI.set(model, MOI.Silent(), true)
    v = MOI.add_variables(model, 4)
    w = MOI.add_constraint(model, v[1], MOI.GreaterThan(0.0))
    x = MOI.add_constraint(model, v[2], MOI.LessThan(0.0))
    y = MOI.add_constraint(model, v[3], MOI.EqualTo(0.0))
    z = MOI.add_constraint(model, v[4], MOI.Interval(0.0, 1.0))
    c = [w, x, y, z]
    a = [1.0, -2.0, 3.0, 4.0]
    tmp = MOI.add_variable(model)
    @testset "$con_f" for con_f in [
        nothing,
        1.0 * tmp,
        1.0 * tmp * tmp,
        MOI.ScalarNonlinearFunction(:exp, Any[tmp]),
    ]
        if con_f !== nothing
            MOI.add_constraint(model, con_f, MOI.LessThan(1.0))
        end
        @testset "$sense" for sense in (MOI.MIN_SENSE, MOI.MAX_SENSE)
            MOI.set(model, MOI.ObjectiveSense(), sense)
            f = (sense == MOI.MIN_SENSE ? 1 : -1) * a' * v
            MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
            MOI.optimize!(model)
            @testset "$i" for i in 1:4
                @test MOI.get(model, MOI.ConstraintDual(), c[i]) ≈ a[i]
            end
        end
    end
    return
end

function test_comprehensive_duals_scalar_affine(; preset="filtersqp")
    model = MOI.instantiate(
        () -> UnoSolver.Optimizer(preset=preset);
        with_cache_type = Float64,
        with_bridge_type = Float64,
    )
    MOI.set(model, MOI.Silent(), true)
    v = MOI.add_variables(model, 4)
    w = MOI.add_constraint(model, 1.0 * v[1], MOI.GreaterThan(0.0))
    x = MOI.add_constraint(model, 1.0 * v[2], MOI.LessThan(0.0))
    y = MOI.add_constraint(model, 1.0 * v[3], MOI.EqualTo(0.0))
    z = MOI.add_constraint(model, 1.0 * v[4], MOI.Interval(0.0, 1.0))
    c = [w, x, y, z]
    a = [1.0, -2.0, 3.0, 4.0]
    tmp = MOI.add_variable(model)
    @testset "$con_f" for con_f in [
        nothing,
        1.0 * tmp * tmp,
        MOI.ScalarNonlinearFunction(:exp, Any[tmp]),
    ]
        if con_f !== nothing
            MOI.add_constraint(model, con_f, MOI.LessThan(1.0))
        end
        @testset "$sense" for sense in (MOI.MIN_SENSE, MOI.MAX_SENSE)
            MOI.set(model, MOI.ObjectiveSense(), sense)
            f = (sense == MOI.MIN_SENSE ? 1 : -1) * a' * v
            MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
            MOI.optimize!(model)
            @testset "$i" for i in 1:4
                @test MOI.get(model, MOI.ConstraintDual(), c[i]) ≈ a[i]
            end
        end
    end
    return
end

function test_comprehensive_duals_scalar_nonlinear(; preset="filtersqp")
    model = MOI.instantiate(
        () -> UnoSolver.Optimizer(preset=preset);
        with_cache_type = Float64,
        with_bridge_type = Float64,
    )
    MOI.set(model, MOI.Silent(), true)
    v = MOI.add_variables(model, 4)
    f = [MOI.ScalarNonlinearFunction(:+, Any[vi, 1.0]) for vi in v]
    w = MOI.add_constraint(model, f[1], MOI.GreaterThan(0.0))
    x = MOI.add_constraint(model, f[2], MOI.LessThan(0.0))
    y = MOI.add_constraint(model, f[3], MOI.EqualTo(0.0))
    z = MOI.add_constraint(model, f[4], MOI.Interval(0.0, 1.0))
    c = [w, x, y, z]
    a = [1.0, -2.0, 3.0, 4.0]
    tmp = MOI.add_variable(model)
    @testset "$con_f" for con_f in [
        nothing,
        1.0 * tmp,
        1.0 * tmp * tmp,
        MOI.ScalarNonlinearFunction(:exp, Any[tmp]),
    ]
        if con_f !== nothing
            MOI.add_constraint(model, con_f, MOI.LessThan(1.0))
        end
        @testset "$sense" for sense in (MOI.MIN_SENSE, MOI.MAX_SENSE)
            MOI.set(model, MOI.ObjectiveSense(), sense)
            f = (sense == MOI.MIN_SENSE ? 1 : -1) * a' * v
            MOI.set(model, MOI.ObjectiveFunction{typeof(f)}(), f)
            MOI.optimize!(model)
            @testset "$i" for i in 1:4
                @test MOI.get(model, MOI.ConstraintDual(), c[i]) ≈ a[i]
            end
        end
    end
    return
end

function test_Parameter_basic(; preset = "filtersqp")
    F, S = MOI.VariableIndex, MOI.Parameter{Float64}
    model = UnoSolver.Optimizer(preset = preset)
    @test MOI.supports_add_constrained_variable(model, S)
    @test !MOI.supports_constraint(model, F, S)
    @test isempty(MOI.get(model, MOI.ListOfConstraintTypesPresent()))
    p1, c1 = MOI.add_constrained_variable(model, MOI.Parameter(1.0))
    @test MOI.is_valid(model, c1)
    @test (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
    @test MOI.get(model, MOI.ListOfConstraintTypesPresent()) == [(F, S)]
    @test MOI.get(model, MOI.NumberOfConstraints{F,S}()) == 1
    @test MOI.get(model, MOI.ListOfConstraintIndices{F,S}()) == [c1]
    p2, c2 = MOI.add_constrained_variable(model, MOI.Parameter(2.0))
    @test MOI.get(model, MOI.NumberOfConstraints{F,S}()) == 2
    @test MOI.get(model, MOI.ListOfConstraintIndices{F,S}()) == [c1, c2]
    return
end

function test_isempty(; preset="filtersqp")
    model = UnoSolver.Optimizer(preset=preset)
    @test MOI.is_empty(model)
    p, _ = MOI.add_constrained_variable(model, MOI.Parameter(1.0))
    @test !MOI.is_empty(model)
    MOI.empty!(model)
    f = zero(MOI.ScalarAffineFunction{Float64})
    MOI.add_constraint(model, f, MOI.EqualTo(0.0))
    @test !MOI.is_empty(model)
    return
end

function test_constraint_bounds(; preset = "filtersqp")
    # The custom backend puts oracle rows before the affine and quadratic rows.
    for (backend, lower, upper) in (
        (MOI.Nonlinear.SparseReverseMode(), [-Inf, 2, -3, -4, 7, 9], [1, Inf, 5, 6, Inf, 10]),
        (_CustomAD(), [-3, -4, -Inf, 2, 7, 9], [5, 6, 1, Inf, Inf, 10]),
    )
        model = UnoSolver.Optimizer(preset = preset)
        MOI.set(model, MOI.AutomaticDifferentiationBackend(), backend)
        x = MOI.add_variables(model, 4)
        MOI.add_constraint(model, 1.0 * x[1], MOI.LessThan(1.0))
        MOI.add_constraint(model, 1.0 * x[2] * x[2], MOI.GreaterThan(2.0))
        oracle = MOI.VectorNonlinearOracle(;
            dimension = 4,
            l = [-3.0, -4.0],
            u = [5.0, 6.0],
            eval_f = (ret, x) -> copyto!(ret, view(x, 1:2)),
            jacobian_structure = [(1, 1), (2, 2)],
            eval_jacobian = (ret, x) -> fill!(ret, 1.0),
            hessian_lagrangian_structure = Tuple{Int,Int}[],
            eval_hessian_lagrangian = (ret, x, mu) -> nothing,
        )
        MOI.add_constraint(model, MOI.VectorOfVariables(x), oracle)
        f = MOI.ScalarNonlinearFunction(:sin, Any[x[3]])
        g = MOI.ScalarNonlinearFunction(:cos, Any[x[4]])
        MOI.add_constraint(model, f, MOI.GreaterThan(7.0))
        MOI.add_constraint(model, g, MOI.Interval(9.0, 10.0))
        bounds = MOI.Utilities.constraint_bounds(model)
        @test bounds.lower == lower
        @test bounds.upper == upper
    end
    return
end

# the primal status after an iteration limit is evaluated with the effective primal_tolerance and acceptable_tolerance
# (preset, then user options): x >= 1 violated by 5e-4 is nearly feasible with acceptable_tolerance = 1e-3 only
function test_iteration_limit_primal_status(; preset = "filtersqp")
    for (start, acceptable_tolerance, status) in (
        (0.5, 1e-3, MOI.INFEASIBLE_POINT),
        (0.9995, 1e-3, MOI.NEARLY_FEASIBLE_POINT),
        (0.9995, 1e-6, MOI.INFEASIBLE_POINT),
        (1.0 - 5e-9, 1e-3, MOI.FEASIBLE_POINT),
        (1.5, 1e-3, MOI.FEASIBLE_POINT),
    )
        model = UnoSolver.Optimizer(preset = preset, max_iterations = 0, primal_tolerance = 1e-8,
                                    acceptable_tolerance = acceptable_tolerance)
        MOI.set(model, MOI.Silent(), true)
        x = MOI.add_variable(model)
        MOI.set(model, MOI.VariablePrimalStart(), x, start)
        MOI.add_constraint(model, 1.0 * x, MOI.GreaterThan(1.0))
        oracle = MOI.VectorNonlinearOracle(;
            dimension = 1,
            l = [0.0],
            u = [3.0],
            eval_f = (ret, x) -> copyto!(ret, x),
            jacobian_structure = [(1, 1)],
            eval_jacobian = (ret, x) -> fill!(ret, 1.0),
            hessian_lagrangian_structure = Tuple{Int,Int}[],
            eval_hessian_lagrangian = (ret, x, mu) -> nothing,
        )
        MOI.add_constraint(model, MOI.VectorOfVariables([x]), oracle)
        f = MOI.ScalarNonlinearFunction(:sqrt, Any[x])
        MOI.add_constraint(model, f, MOI.LessThan(2.0))
        MOI.optimize!(model)
        @test MOI.get(model, MOI.TerminationStatus()) == MOI.ITERATION_LIMIT
        @test MOI.get(model, MOI.VariablePrimal(), x) == start
        @test MOI.get(model, MOI.PrimalStatus()) == status
    end
    # without user tolerances, those of the preset are used: a violation of 5e-7 is within the primal tolerance of
    # filtersqp (1e-6), but not of ipopt (1e-8, acceptable 1e-6)
    model = UnoSolver.Optimizer(preset = preset, max_iterations = 0)
    MOI.set(model, MOI.Silent(), true)
    x = MOI.add_variable(model)
    MOI.set(model, MOI.VariablePrimalStart(), x, 1.0 - 5e-7)
    MOI.add_constraint(model, 1.0 * x, MOI.GreaterThan(1.0))
    MOI.optimize!(model)
    @test MOI.get(model, MOI.PrimalStatus()) ==
          (preset == "ipopt" ? MOI.NEARLY_FEASIBLE_POINT : MOI.FEASIBLE_POINT)
    return
end

end  # module TestMOIWrapper

moi_preset = haskey(ENV, "UNO_PRESET_MOI") ? ENV["UNO_PRESET_MOI"] : "filtersqp"
TestMOIWrapper.runtests(preset=moi_preset)
