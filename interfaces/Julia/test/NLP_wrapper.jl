@testset "preset = $preset" for preset in ("filterslp",)
    @testset "LP solver = $lp" for lp in ("BQPD", "HIGHS")
        @testset "uno_model -- uno_solver -- uno_optimize -- HS15 -- $(hessian_model) Hessian" for hessian_model in ("exact", "LBFGS", "LSR1")
            nlp = CUTEstModel{Float64}("HS15")
            model = uno_model(nlp)
            solver = uno_solver(preset=preset, print_solution=true, LP_solver=lp, hessian_model=hessian_model)
            @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

            optimization_status = UnoSolver.uno_get_optimization_status(solver)
            solution_status = UnoSolver.uno_get_solution_status(solver)
            solution_objective = UnoSolver.uno_get_solution_objective(solver)
            solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
            solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
            solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)

            primal_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_primal_solution(solver, primal_solution)

            constraint_dual_solution = Vector{Float64}(undef, nlp.meta.ncon)
            UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

            lower_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

            upper_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

            for i in 1:nlp.meta.nvar
                @test primal_solution[i] == UnoSolver.uno_get_primal_solution_component(solver, i)
                @test lower_bound_dual_solution[i] == UnoSolver.uno_get_lower_bound_dual_solution_component(solver, i)
                @test upper_bound_dual_solution[i] == UnoSolver.uno_get_upper_bound_dual_solution_component(solver, i)
            end

            for j in 1:nlp.meta.ncon
                @test constraint_dual_solution[j] == UnoSolver.uno_get_constraint_dual_solution_component(solver, j)
            end

            finalize(nlp)
        end

        @testset "uno -- CUTEst -- BYRDSPHR -- $(hessian_model) Hessian" for hessian_model in ("exact", "LBFGS", "LSR1")
            nlp = CUTEstModel{Float64}("BYRDSPHR")
            stats = uno(nlp, preset=preset, print_solution=true, LP_solver=lp, hessian_model=hessian_model)
            model, solver = stats.model, stats.solver

            optimization_status = UnoSolver.uno_get_optimization_status(solver)
            solution_status = UnoSolver.uno_get_solution_status(solver)
            solution_objective = UnoSolver.uno_get_solution_objective(solver)
            solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
            solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
            solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)

            primal_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_primal_solution(solver, primal_solution)

            constraint_dual_solution = Vector{Float64}(undef, nlp.meta.ncon)
            UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

            lower_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

            upper_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

            for i in 1:nlp.meta.nvar
                @test stats.solution[i] == UnoSolver.uno_get_primal_solution_component(solver, i)
                @test stats.multipliers_L[i] == UnoSolver.uno_get_lower_bound_dual_solution_component(solver, i)
                @test stats.multipliers_U[i] == UnoSolver.uno_get_upper_bound_dual_solution_component(solver, i)
            end

            for j in 1:nlp.meta.ncon
                @test stats.multipliers[j] == UnoSolver.uno_get_constraint_dual_solution_component(solver, j)
            end

            finalize(nlp)
        end
    end
end

@testset "preset = $preset" for preset in ("filtersqp", "funnelsqp")
    @testset "QP solver = $qp" for qp in ("BQPD",)
        @testset "uno_model -- uno_solver -- uno_optimize -- HS15 -- $(hessian_model) Hessian" for hessian_model in ("exact", "LBFGS", "LSR1")
            nlp = CUTEstModel{Float64}("HS15")
            model = uno_model(nlp)
            solver = uno_solver(preset=preset, print_solution=true, QP_solver=qp, hessian_model=hessian_model)
            @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

            optimization_status = UnoSolver.uno_get_optimization_status(solver)
            solution_status = UnoSolver.uno_get_solution_status(solver)
            solution_objective = UnoSolver.uno_get_solution_objective(solver)
            solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
            solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
            solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)

            primal_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_primal_solution(solver, primal_solution)

            constraint_dual_solution = Vector{Float64}(undef, nlp.meta.ncon)
            UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

            lower_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

            upper_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

            for i in 1:nlp.meta.nvar
                @test primal_solution[i] == UnoSolver.uno_get_primal_solution_component(solver, i)
                @test lower_bound_dual_solution[i] == UnoSolver.uno_get_lower_bound_dual_solution_component(solver, i)
                @test upper_bound_dual_solution[i] == UnoSolver.uno_get_upper_bound_dual_solution_component(solver, i)
            end

            for j in 1:nlp.meta.ncon
                @test constraint_dual_solution[j] == UnoSolver.uno_get_constraint_dual_solution_component(solver, j)
            end

            finalize(nlp)
        end

        @testset "uno -- CUTEst -- BYRDSPHR -- $(hessian_model) Hessian" for hessian_model in ("exact", "LBFGS", "LSR1")
            nlp = CUTEstModel{Float64}("BYRDSPHR")
            stats = uno(nlp, preset=preset, print_solution=true, QP_solver=qp, hessian_model=hessian_model)
            model, solver = stats.model, stats.solver

            optimization_status = UnoSolver.uno_get_optimization_status(solver)
            solution_status = UnoSolver.uno_get_solution_status(solver)
            solution_objective = UnoSolver.uno_get_solution_objective(solver)
            solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
            solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
            solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)

            primal_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_primal_solution(solver, primal_solution)

            constraint_dual_solution = Vector{Float64}(undef, nlp.meta.ncon)
            UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

            lower_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

            upper_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
            UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

            for i in 1:nlp.meta.nvar
                @test stats.solution[i] == UnoSolver.uno_get_primal_solution_component(solver, i)
                @test stats.multipliers_L[i] == UnoSolver.uno_get_lower_bound_dual_solution_component(solver, i)
                @test stats.multipliers_U[i] == UnoSolver.uno_get_upper_bound_dual_solution_component(solver, i)
            end

            for j in 1:nlp.meta.ncon
                @test stats.multipliers[j] == UnoSolver.uno_get_constraint_dual_solution_component(solver, j)
            end

            finalize(nlp)
        end
    end
end

@testset "preset = $preset" for preset in ("ipopt",)
    for linear_solver in ("MUMPS", "SSIDS", "MA27", "MA57", "MA86", "HIPO")
        (linear_solver == "SSIDS") && (!haskey(ENV, "OMP_CANCELLATION") || !haskey(ENV, "OMP_PROC_BIND")) && continue
        (linear_solver in ("MA27", "MA57", "MA86")) && !(@ccall HSL_jll.libhsl.LIBHSL_isfunctional()::Bool) && continue

        @testset "linear solver = $linear_solver" begin
            @testset "uno_model -- uno_solver -- uno_optimize -- HS15 -- $(hessian_model) Hessian" for hessian_model in ("exact", "LBFGS")
                nlp = CUTEstModel{Float64}("HS15")
                model = uno_model(nlp)
                solver = uno_solver(preset=preset, print_solution=true, linear_solver=linear_solver, hessian_model=hessian_model)
                @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

                optimization_status = UnoSolver.uno_get_optimization_status(solver)
                solution_status = UnoSolver.uno_get_solution_status(solver)
                solution_objective = UnoSolver.uno_get_solution_objective(solver)
                solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
                solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
                solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)

                primal_solution = Vector{Float64}(undef, nlp.meta.nvar)
                UnoSolver.uno_get_primal_solution(solver, primal_solution)

                constraint_dual_solution = Vector{Float64}(undef, nlp.meta.ncon)
                UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

                lower_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
                UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

                upper_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
                UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

                for i in 1:nlp.meta.nvar
                    @test primal_solution[i] == UnoSolver.uno_get_primal_solution_component(solver, i)
                    @test lower_bound_dual_solution[i] == UnoSolver.uno_get_lower_bound_dual_solution_component(solver, i)
                    @test upper_bound_dual_solution[i] == UnoSolver.uno_get_upper_bound_dual_solution_component(solver, i)
                end

                for j in 1:nlp.meta.ncon
                    @test constraint_dual_solution[j] == UnoSolver.uno_get_constraint_dual_solution_component(solver, j)
                end

                finalize(nlp)
            end

            @testset "uno -- CUTEst -- BYRDSPHR -- $(hessian_model) Hessian" for hessian_model in ("exact", "LBFGS")
                nlp = CUTEstModel{Float64}("BYRDSPHR")
                stats = uno(nlp, preset=preset, print_solution=true, linear_solver=linear_solver, hessian_model=hessian_model)
                model, solver = stats.model, stats.solver

                optimization_status = UnoSolver.uno_get_optimization_status(solver)
                solution_status = UnoSolver.uno_get_solution_status(solver)
                solution_objective = UnoSolver.uno_get_solution_objective(solver)
                solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
                solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
                solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)

                primal_solution = Vector{Float64}(undef, nlp.meta.nvar)
                UnoSolver.uno_get_primal_solution(solver, primal_solution)

                constraint_dual_solution = Vector{Float64}(undef, nlp.meta.ncon)
                UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

                lower_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
                UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

                upper_bound_dual_solution = Vector{Float64}(undef, nlp.meta.nvar)
                UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

                for i in 1:nlp.meta.nvar
                    @test stats.solution[i] == UnoSolver.uno_get_primal_solution_component(solver, i)
                    @test stats.multipliers_L[i] == UnoSolver.uno_get_lower_bound_dual_solution_component(solver, i)
                    @test stats.multipliers_U[i] == UnoSolver.uno_get_upper_bound_dual_solution_component(solver, i)
                end

                for j in 1:nlp.meta.ncon
                    @test stats.multipliers[j] == UnoSolver.uno_get_constraint_dual_solution_component(solver, j)
                end

                finalize(nlp)
            end
        end
    end
end

# a model without Hessian matrix keeps the default Hessian metadata of NLPModelMeta (nnzh = nvar (nvar + 1) / 2): the
# adapter must not pass this count with empty Hessian arrays (review M5)
mutable struct NoHessianModel <: AbstractNLPModel{Float64, Vector{Float64}}
    meta::NLPModelMeta{Float64, Vector{Float64}}
    counters::Counters
end

NLPModels.obj(nlp::NoHessianModel, x::AbstractVector) = sum(abs2, x)
function NLPModels.grad!(nlp::NoHessianModel, x::AbstractVector, g::AbstractVector)
    g .= 2 .* x
    return g
end
function NLPModels.hprod!(nlp::NoHessianModel, x::AbstractVector, v::AbstractVector, Hv::AbstractVector; obj_weight=1.0)
    Hv .= 2 .* obj_weight .* v
    return Hv
end
function NLPModels.hprod!(nlp::NoHessianModel, x::AbstractVector, y::AbstractVector, v::AbstractVector,
                          Hv::AbstractVector; obj_weight=1.0)
    return NLPModels.hprod!(nlp, x, v, Hv; obj_weight=obj_weight)
end

@testset "Model without Hessian matrix, default Hessian metadata ($(hprod ? "Hessian operator" : "gradient only"))" for hprod in (false, true)
    meta = NLPModelMeta(2; x0=[1.0, 2.0], hess_available=false, hprod_available=hprod, jac_available=false,
                        jprod_available=false, jtprod_available=false)
    @test meta.nnzh == 3  # the default count of a dense lower triangle
    nlp = NoHessianModel(meta, Counters())
    stats = uno(nlp; preset="filtersqp", logger="SILENT")
    @test stats.status == :first_order
    @test stats.solution ≈ [0.0, 0.0] atol = 1e-6
end
