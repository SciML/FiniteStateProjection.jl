using Test
using Catalyst: @reaction_network
using FiniteStateProjection: AbstractIndexHandler, DefaultIndexHandler, FSPSystem,
    PermutingIndexHandler, RateFunction, SteadyState
import FiniteStateProjection:
    build_rhs_firstpass, build_rhs_header, build_rhs_secondpass, build_rhs_singlepass_ss,
    getsubstitutions, pairedindices, singleindices
using SciMLBase: NullParameters, ODEProblem, SteadyStateProblem
import Base: LinearIndices, vec
import SparseArrays: SparseMatrixCSC, nnz

struct DelegatingIndexHandler{N} <: AbstractIndexHandler
    delegate::DefaultIndexHandler{N}
end

DelegatingIndexHandler{N}() where {N} = DelegatingIndexHandler(DefaultIndexHandler{N}())

singleindices(ih::DelegatingIndexHandler, arr::AbstractArray) = singleindices(ih.delegate, arr)
singleindices(ih::DelegatingIndexHandler, dims::Tuple) = singleindices(ih.delegate, dims)
pairedindices(ih::DelegatingIndexHandler, arr::AbstractArray, shift::CartesianIndex) =
    pairedindices(ih.delegate, arr, shift)
pairedindices(ih::DelegatingIndexHandler, dims::Tuple, shift::CartesianIndex) =
    pairedindices(ih.delegate, dims, shift)
getsubstitutions(ih::DelegatingIndexHandler, rs; state_sym) =
    getsubstitutions(ih.delegate, rs; state_sym)
LinearIndices(ih::DelegatingIndexHandler, arr) = LinearIndices(ih.delegate, arr)
vec(ih::DelegatingIndexHandler, arr) = vec(ih.delegate, arr)

function build_rhs_header(::FSPSystem{<:DelegatingIndexHandler})
    return quote
        birth, death = p
    end
end

struct ReverseIndexHandler <: AbstractIndexHandler end

pairedindices(::ReverseIndexHandler, arr, shift) = pairedindices(DefaultIndexHandler{1}(), arr, shift)
getsubstitutions(::ReverseIndexHandler, rs; state_sym) =
    getsubstitutions(DefaultIndexHandler{1}(), rs; state_sym)
LinearIndices(::ReverseIndexHandler, dims::Tuple{Int}) = only(dims):-1:1
LinearIndices(ih::ReverseIndexHandler, arr::AbstractVector) = LinearIndices(ih, size(arr))
vec(::ReverseIndexHandler, arr::AbstractVector) = reverse(arr)

build_rhs_firstpass(::FSPSystem{<:DelegatingIndexHandler{2}}) = :(du .= 2 .* u)
build_rhs_secondpass(::FSPSystem{<:DelegatingIndexHandler{2}}) = :(du .+= 3)
build_rhs_singlepass_ss(::FSPSystem{<:DelegatingIndexHandler{2}}) = :(du .= 4 .* u)

const DefaultHandlerWithCustomPasses = FSPSystem{DefaultIndexHandler{2}, Vector{RateFunction}}

build_rhs_firstpass(::DefaultHandlerWithCustomPasses) = :(du .= 2 .* u)
build_rhs_secondpass(::DefaultHandlerWithCustomPasses) = :(du .+= 3)
build_rhs_singlepass_ss(::DefaultHandlerWithCustomPasses) = :(du .= 4 .* u)

@testset "Public index-handler interface" begin
    rs = @reaction_network begin
        birth, 0 --> X
        death, X --> 0
    end
    pmap = [:birth => 2.0, :death => 1.0]
    u0 = [1.0, 0.0, 0.0]

    default_system = FSPSystem(rs)
    custom_system = FSPSystem(rs, DelegatingIndexHandler{1}())

    default_matrix = SparseMatrixCSC(default_system, size(u0), pmap, 0.0)
    custom_matrix = SparseMatrixCSC(custom_system, size(u0), pmap, 0.0)
    @test custom_matrix == default_matrix

    default_problem = ODEProblem(default_system, u0, (0.0, 1.0), pmap)
    custom_problem = ODEProblem(custom_system, u0, (0.0, 1.0), pmap)
    default_du = similar(u0)
    custom_du = similar(u0)
    default_problem.f(default_du, u0, default_problem.p, 0.0)
    custom_problem.f(custom_du, u0, custom_problem.p, 0.0)
    @test custom_du == default_du
end

@testset "Custom generated RHS passes" begin
    rs = @reaction_network begin
        birth, 0 --> A
        death, A + B --> 0
    end
    sys = FSPSystem(rs, DelegatingIndexHandler{2}())
    pmap = [:birth => 2.0, :death => 1.0]
    u = [1.0 2.0; 3.0 4.0]
    du = similar(u)

    transient = ODEProblem(sys, u, (0.0, 1.0), pmap)
    transient.f(du, u, transient.p, 0.0)
    @test du == [5.0 7.0; 9.0 11.0]

    steady = SteadyStateProblem(sys, u, pmap)
    steady.f(du, u, steady.p, 0.0)
    @test du == [4.0 8.0; 12.0 16.0]
end

@testset "Custom generated RHS passes with the default index handler" begin
    rs = @reaction_network begin
        2.0, 0 --> A
        1.0, A + B --> 0
    end
    default_sys = FSPSystem(rs)
    sys = FSPSystem(rs, default_sys.ih, RateFunction[default_sys.rfs...])
    u = [1.0 2.0; 3.0 4.0]
    du = similar(u)

    transient = ODEProblem(sys, u, (0.0, 1.0))
    transient.f(du, u, transient.p, 0.0)
    @test du == [5.0 7.0; 9.0 11.0]

    steady = SteadyStateProblem(sys, u)
    steady.f(du, u, steady.p, 0.0)
    @test du == [4.0 8.0; 12.0 16.0]
end

@testset "Broad generated RHS hook overrides in an isolated process" begin
    script = raw"""
    using Test
    using FiniteStateProjection
    import FiniteStateProjection: build_rhs_firstpass, build_rhs_secondpass, build_rhs_singlepass_ss

    build_rhs_firstpass(::FSPSystem{IH}) where {IH <: AbstractIndexHandler} = :(du .= 2 .* u)
    build_rhs_secondpass(::FSPSystem{IH}) where {IH <: AbstractIndexHandler} = :(du .+= 3)
    build_rhs_singlepass_ss(::FSPSystem{IH}) where {IH <: AbstractIndexHandler} = :(du .= 4 .* u)

    @testset "Broad builder overrides" begin
        rs = @reaction_network begin
            2.0, 0 --> X
            1.0, X --> 0
        end
        sys = FSPSystem(rs)
        u = [1.0, 2.0, 3.0]
        du = similar(u)

        transient = ODEProblem(sys, u, (0.0, 1.0))
        transient.f(du, u, transient.p, 0.0)
        @test du == [5.0, 7.0, 9.0]

        steady = SteadyStateProblem(sys, u)
        steady.f(du, u, steady.p, 0.0)
        @test du == [4.0, 8.0, 12.0]
    end
    """
    project = dirname(Base.active_project())
    @test success(pipeline(`$(Base.julia_cmd()) --startup-file=no --project=$project -e $script`; stdout, stderr))
end

@testset "Generated RHS bounds checks" begin
    rs = @reaction_network begin
        1.5, 0 --> A
        2.0, A --> B
        0.75, B --> 0
    end
    sys = FSPSystem(rs)
    u = [0.5 0.04 0.1; 0.125 0.2 0.035]
    for prob in (ODEProblem(sys, u, (0.0, 1.0)), SteadyStateProblem(sys, u))
        du = similar(u)
        checked = similar(u)
        prob.f(du, u, prob.p, 0.0)
        prob.f(view(checked, :, :), u, prob.p, 0.0)
        @test isequal(du, checked)
        prob.f(checked, view(u, :, :), prob.p, 0.0)
        @test isequal(du, checked)
        @test_throws BoundsError prob.f(zeros(3, 2), u, prob.p, 0.0)

        empty = zeros(0, 3)
        @test isnothing(prob.f(similar(empty), empty, prob.p, 0.0))
    end
end

@testset "Sparse assembly parameter handling" begin
    constant_rates = @reaction_network begin
        2.0, 0 --> X
        3.0, X --> 0
    end
    for sys in (FSPSystem(constant_rates), FSPSystem(constant_rates, DelegatingIndexHandler{1}()))
        @test SparseMatrixCSC(sys, (3,), NullParameters(), 0.0) ==
            [-2.0 3.0 0.0; 2.0 -5.0 6.0; 0.0 2.0 -8.0]
        @test SparseMatrixCSC(sys, (3,), NullParameters(), SteadyState()) ==
            [-2.0 3.0 0.0; 2.0 -5.0 6.0; 0.0 2.0 -6.0]
        @test size(SparseMatrixCSC(sys, (0,), NullParameters(), 0.0)) == (0, 0)
        @test size(SparseMatrixCSC(sys, (0,), NullParameters(), SteadyState())) == (0, 0)
    end

    parameterized = @reaction_network begin
        birth, 0 --> X
        death, X --> 0
    end
    sys = FSPSystem(parameterized)
    pmap = [:birth => big"9007199254740993", :death => big"2"]
    @test SparseMatrixCSC(sys, (3,), pmap, 0.0)[2, 2] == -9007199254740996.0
    @test_throws KeyError SparseMatrixCSC(sys, (3,), pmap[1:1], 0.0)
    @test_throws KeyError SparseMatrixCSC(sys, (3,), pmap[1:1], SteadyState())
end

@testset "Steady-state diagonal aggregation" begin
    rs = @reaction_network begin
        1.0, 0 --> X
        1.0e16, X --> X
        2.0, X --> 0
    end
    expected = [-1.0 2.0 0.0; 1.0 -2.0 4.0; 0.0 1.0 -4.0]
    default_system = FSPSystem(rs)
    reverse_system = FSPSystem(rs, ReverseIndexHandler())
    p = NullParameters()

    # At X = 1 the self-transition rounds away the preceding -1 contribution.
    @test SparseMatrixCSC(default_system, (3,), p, SteadyState()) == expected
    @test SparseMatrixCSC(reverse_system, (3,), p, SteadyState()) == expected[3:-1:1, 3:-1:1]
    for sys in (default_system, reverse_system)
        @test size(SparseMatrixCSC(sys, (0,), p, SteadyState())) == (0, 0)
        only_self = SparseMatrixCSC(sys, (1,), p, SteadyState())
        @test only_self == zeros(1, 1)
        @test nnz(only_self) == 1
    end
end

@testset "Index handler error handling" begin
    rs = @reaction_network begin
        k1, 0 --> A
        k2, A --> 0
        k3, 0 --> B
    end

    @testset "PermutingIndexHandler rejects a wrong number of species" begin
        @test_throws DimensionMismatch PermutingIndexHandler(rs, [:A])
    end

    @testset "PermutingIndexHandler rejects an unknown species" begin
        @test_throws ErrorException PermutingIndexHandler(rs, [:A, :C])
    end

    @testset "PermutingIndexHandler rejects a repeated species" begin
        @test_throws ArgumentError PermutingIndexHandler(rs, [:A, :A])
    end

    @testset "pairedindices rejects a dimension tuple of the wrong length" begin
        ih = DefaultIndexHandler{2}()
        @test_throws DimensionMismatch pairedindices(ih, (3,), CartesianIndex(1, 0))
        @test_throws DimensionMismatch pairedindices(ih, (3, 3, 3), CartesianIndex(1, 0))
    end

    @testset "pairedindices accepts a dimension tuple of the right length" begin
        ih = DefaultIndexHandler{2}()
        @test length(collect(pairedindices(ih, (3, 3), CartesianIndex(1, 0)))) == 6
    end
end
