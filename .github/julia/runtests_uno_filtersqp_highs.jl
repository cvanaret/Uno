# Copyright (c) 2025: Charlie Vanaret and contributors
#
# Use of this source code is governed by an MIT-style license that can be found
# in the LICENSE.md file or at https://opensource.org/licenses/MIT.

# For help with this file, please contact `@odow` on GitHub.

using Test

import AmplNLWriter
import MathOptInterface as MOI
import MINLPTests
import Uno_jll

"""
    Optimizer()

Create a new `AmplNLWriter.Optimizer` object that uses Uno as the backing
solver.
"""
function Optimizer(options)
    return AmplNLWriter.Optimizer(Uno_jll.amplexe, options)
end

# Note: the HiGHS QP solver tolerates only positive semi-definite Hessians
# We therefore use primal inertia correction (and drop the LPs)
Optimizer_Uno_filtersqp() = Optimizer(["logger=SILENT", "preset=filtersqp", "inertia_correction_strategy=primal", "QP_solver=HiGHS", "max_iterations=10000", "unbounded_objective_threshold=-1e15"])

# drop the LPs
instances = readlines(joinpath(@__DIR__, "MINLPTests/NLP.txt"))

# strip the prefix
function strip_prefix(instances, prefix)
    cleaned_instances = String[]
    for instance in instances
        instance = strip(instance)
        startswith(instance, prefix) && push!(cleaned_instances, replace(instance, prefix => ""; count = 1))
    end
    return cleaned_instances
end

primal_target = Dict(
    MINLPTests.FEASIBLE_PROBLEM => MOI.FEASIBLE_POINT,
    MINLPTests.INFEASIBLE_PROBLEM => MOI.INFEASIBLE_POINT,
)
primal_tol = 1e-4
objective_tol = 1e-4

# This testset runs https://github.com/jump-dev/MINLPTests.jl
nlp_expr_instances = strip_prefix(instances, "nlp_expr_")
nlp_expr_excluded = [
    "003_014",  # Local solution
    "004_010",  # Local solution
    "004_011",  # Local solution
    # Remove once https://github.com/cvanaret/Uno/issues/39 is fixed
    "005_010",
    "007_010",
    "008_010",  # Local solution
    # Okay to exclude forever: AmplNLWriter does not support
    # user-defined functions.
    "006_010",
]
nlp_expr_instances = setdiff(nlp_expr_instances, nlp_expr_excluded)

if !isempty(nlp_expr_instances)
    MINLPTests.test_directory(
        "nlp-expr",
        Optimizer_Uno_filtersqp;
        include = nlp_expr_instances,
        primal_target, objective_tol, primal_tol
    )
end
# This function tests convex nonlinear programs. Test failures here should
# never be allowed, because even local NLP solvers should find the global
# optimum.
nlp_cvx_expr_instances = strip_prefix(instances, "nlp_cvx_expr_")
nlp_cvx_expr_excluded = [
    "110_010" # HiGHS cannot solve the first QP (https://github.com/ERGO-Code/HiGHS/issues/2489)
]
nlp_cvx_expr_instances = setdiff(nlp_cvx_expr_instances, nlp_cvx_expr_excluded)

if !isempty(nlp_cvx_expr_instances)
    MINLPTests.test_directory(
        "nlp-cvx-expr",
        Optimizer_Uno_filtersqp;
        include = nlp_cvx_expr_instances,
        primal_target, objective_tol, primal_tol
    )
end

# This testset runs the full gamut of MOI.Test.runtests. There are a number of
# tests in here with weird edge cases, so a variety of exclusions are expected.
@testset "MathOptInterface.test" begin
    optimizer = MOI.instantiate(
        Optimizer_Uno_filtersqp;
        with_cache_type = Float64,
        with_bridge_type = Float64,
    )
    MOI.Test.runtests(
        optimizer,
        MOI.Test.Config(
            # These are pretty loose tolerances so that all tests pass. There
            # are few tests with weird numerics. If tests fail because of
            # tolerances, it might be okay to make these looser, or you could
            # tighten the tolerances used by Uno.
            atol = 1e-4,
            rtol = 1e-4,
            optimal_status = MOI.LOCALLY_SOLVED,
            infeasible_status = MOI.LOCALLY_INFEASIBLE,
            exclude = Any[
                # It's okay to exclude BasisStatus, since AmplNLWriter doesn't
                # support this information, so too with ObjectiveBound, since
                # Uno is a local NLP solver.
                MOI.VariableBasisStatus,
                MOI.ConstraintBasisStatus,
                MOI.ObjectiveBound,
            ],
        );
        exclude = [
            # ==================================================================
            # The following tests are bugs.
            #
            # We should fix issues in Uno, and then try removing these lines.
            #
            # These tests return OTHER_LIMIT instead of LOCALLY_INFEASIBLE. It
            # might be acceptable to leave this as-is, but it would be better to
            # fix.
            r"^test_conic_NormInfinityCone_INFEASIBLE$",
            r"^test_conic_NormOneCone_INFEASIBLE$",
            r"^test_conic_linear_INFEASIBLE$",
            r"^test_conic_linear_INFEASIBLE_2$",
            r"^test_linear_INFEASIBLE$",
            r"^test_linear_INFEASIBLE_2$",
            r"^test_quadratic_SecondOrderCone_basic$",
            r"^test_quadratic_nonconvex_constraint_basic$",
            r"^test_solve_DualStatus_INFEASIBILITY_CERTIFICATE_",
            # ==================================================================
            # The following tests are okay to exclude forever.
            #
            # Uno does not support integrality, and AmplNLWriter has no way of
            # telling if a particular binary supports integers or not (it
            # defaults to assuming yes).
            "Indicator",
            r"[Ii]nteger",
            "Semicontinuous",
            "Semiinteger",
            "SOS1",
            "SOS2",
            "ZeroOne",
            r"^test_cpsat_",
            r"^test_attribute_SolverVersion$",
            r"^test_nonlinear_invalid$",
            r"^test_basic_VectorNonlinearFunction_",
            # MPEC instances
            "_complementarity",
            # ==================================================================
            # LPs: with primal regularization, the zero Hessian is regularized
            # into a proximal term (steps capped at ~1/δ, multipliers shifted by
            # δ·d). This workflow tests convex SQP, not LPs.
            r"^test_linear_",
            r"^test_solve_TerminationStatus_DUAL_INFEASIBLE$",
        ],
    )
end
