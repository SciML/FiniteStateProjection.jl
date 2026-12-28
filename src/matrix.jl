function create_sparsematrix(sys::FSPSystem, dims::NTuple, ps, t)
    Ntot = prod(dims)
    lind = LinearIndices(sys.ih, dims)
    ps_tuple = ps isa SciMLBase.NullParameters ? () : Tuple(ps)

    I = Int[]
    J = Int[]
    V = Float64[]

    predsize = Ntot * (length(equations(sys.rs)) + 1)

    sizehint!(I, predsize)
    sizehint!(J, predsize)
    sizehint!(V, predsize)

    _append_diagonal!(I, J, V, sys.rfs, lind, singleindices(sys.ih, dims), t, ps_tuple)

    S::Matrix{Int64} = netstoichmat(sys.rs)
    for (i, rf) in enumerate(sys.rfs)
        shift = CartesianIndex(Tuple(@view S[:, i]))
        _append_offdiag!(I, J, V, rf, lind, pairedindices(sys.ih, dims, shift), t, ps_tuple)
    end

    return sparse(I, J, V)
end

function _append_diagonal!(I, J, V, rfs, lind, indices, t, ps::Tuple)
    for idx in indices
        idx_lin = lind[idx]
        push!(I, idx_lin)
        push!(J, idx_lin)
        rate = foldl(rfs; init = 0.0) do rate, rf
            rate - rf(idx, t, ps...)
        end
        push!(V, rate)
    end
    return nothing
end

function _append_offdiag!(I, J, V, rf, lind, indices, t, ps::Tuple)
    for (idx_in, idx_out) in indices
        push!(I, lind[idx_out])
        push!(J, lind[idx_in])
        push!(V, rf(idx_in, t, ps...))
    end
    return nothing
end

function create_sparsematrix_ss(sys::FSPSystem, dims::NTuple, ps)
    Ntot = prod(dims)
    lind = LinearIndices(sys.ih, dims)
    ps_tuple = ps isa SciMLBase.NullParameters ? () : Tuple(ps)
    nreactions = length(sys.rfs)
    diagonal = if sys.ih isa DefaultIndexHandler && nreactions > 1
        (Vector{Float64}(undef, Ntot), falses(Ntot))
    else
        nothing
    end

    I = Int[]
    J = Int[]
    V = Float64[]

    predsize = Ntot * (diagonal === nothing ? 2 * nreactions : nreactions + 1)

    sizehint!(I, predsize)
    sizehint!(J, predsize)
    sizehint!(V, predsize)

    S::Matrix{Int64} = netstoichmat(sys.rs)
    for (i, rf) in enumerate(sys.rfs)
        shift = CartesianIndex(Tuple(@view S[:, i]))
        _append_ss_reaction!(I, J, V, diagonal, rf, lind, pairedindices(sys.ih, dims, shift), ps_tuple)
    end

    if diagonal !== nothing
        values, touched = diagonal
        for col in eachindex(touched)
            if touched[col]
                push!(I, col)
                push!(J, col)
                push!(V, values[col])
            end
        end
    end

    return sparse(I, J, V)
end

function _append_ss_reaction!(I, J, V, ::Nothing, rf, lind, indices, ps::Tuple)
    for (idx_in, idx_out) in indices
        col = lind[idx_in]
        push!(I, lind[idx_out])
        push!(J, col)
        rate = rf(idx_in, 0, ps...)
        push!(V, rate)

        push!(I, col)
        push!(J, col)
        push!(V, -rate)
    end
    return nothing
end

function _append_ss_reaction!(I, J, V, diagonal::Tuple, rf, lind, indices, ps::Tuple)
    for (idx_in, idx_out) in indices
        col = lind[idx_in]
        row = lind[idx_out]
        rate = rf(idx_in, 0, ps...)
        if row == col
            _accumulate_ss_diagonal!(diagonal, col, convert(Float64, rate))
        else
            push!(I, row)
            push!(J, col)
            push!(V, rate)
        end
        _accumulate_ss_diagonal!(diagonal, col, convert(Float64, -rate))
    end
    return nothing
end

@inline function _accumulate_ss_diagonal!(diagonal, col, value)
    values, touched = diagonal
    # Match sparse's duplicate summation, starting with the first stored value.
    values[col] = touched[col] ? values[col] + value : value
    touched[col] = true
    return nothing
end

"""
    SparseArrays.SparseMatrixCSC(sys::FSPSystem, dims::NTuple, ps, t::Real)

Converts an FSP system into a sparse matrix defining the time-dependent Chemical
Master Equation.

# Arguments
- `sys`: FSP system to convert.
- `dims`: Dimensions of the truncated FSP state array.
- `pmap`: Iterable of parameter-value pairs, or `SciMLBase.NullParameters()`.
- `t`: Time at which to evaluate a time-dependent rate law.

# Returns
- A sparse matrix acting on the state vector produced by [`vec`](@ref Base.vec).
"""
function SparseArrays.SparseMatrixCSC(sys::FSPSystem, dims::NTuple, pmap, t::Real)
    return create_sparsematrix(sys, dims, pmap_to_p(sys, pmap), t)
end

"""
    SparseArrays.SparseMatrixCSC(sys::FSPSystem, dims::NTuple, ps, ::SteadyState)

Converts an FSP system into the sparse matrix for its steady-state Chemical Master
Equation formulation.

# Arguments
- `sys`: FSP system to convert.
- `dims`: Dimensions of the truncated FSP state array.
- `pmap`: Iterable of parameter-value pairs, or `SciMLBase.NullParameters()`.
- `SteadyState()`: Dispatch marker selecting the formulation that drops transitions
  leaving the truncated state space.

# Returns
- A sparse matrix acting on the state vector produced by [`vec`](@ref Base.vec).
"""
function SparseArrays.SparseMatrixCSC(sys::FSPSystem, dims::NTuple, pmap, ::SteadyState)
    return create_sparsematrix_ss(sys, dims, pmap_to_p(sys, pmap))
end
