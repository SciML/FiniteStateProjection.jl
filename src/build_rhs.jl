"""
    unpackparams(sys::FSPSystem, psym::Symbol)

Returns code unpacking the parameters of the system from the symbol
`psym` in the form `(p1, p2, ...) = psym`. This should be called in
all overloads of [`build_rhs_header`](@ref). It is assumed that
the variable `psym` represents an `AbstractVector`.

See also: [`build_rhs_header`](@ref), [`build_rhs`](@ref)
"""
function unpackparams(sys::FSPSystem, psym::Symbol)
    param_names = Expr(:tuple, getname.(parameters(sys.rs))...)

    return quote
        $(param_names) = $(psym)
    end
end

"""
    build_rhs_header(sys::FSPSystem)

Returns initialization code for the generated RHS function. The default implementation
unpacks the vector parameter `p` supplied by DifferentialEquations.jl.

# Arguments
- `sys`: FSP system whose parameter ordering determines the generated code.

# Returns
- An expression evaluated at the start of the generated RHS function.

# Extension Rules
Custom index handlers with a different parameter representation may import and extend
this function for their corresponding `FSPSystem` specialization.

See also: [`unpackparams`](@ref), [`build_rhs`](@ref)
"""
function build_rhs_header(sys::FSPSystem)
    return quote
        ps = p
        $(unpackparams(sys, :ps))
    end
end

##

@inline _rhs_getindex(A, i) = @inbounds A[i]
@inline _rhs_setindex!(A, x, i) = @inbounds setindex!(A, x, i)

function _rhs_accessors(unchecked)
    if unchecked
        return GlobalRef(@__MODULE__, :_rhs_getindex), GlobalRef(@__MODULE__, :_rhs_setindex!)
    end
    return GlobalRef(Base, :getindex), GlobalRef(Base, :setindex!)
end

_rhs_inbounds(u, du, limits) = false
@inline function _rhs_inbounds(u::Array{<:Any, N}, du::Array{<:Any, N}, limits::NTuple{N, Int}) where {N}
    return axes(u) == axes(du) && all(i -> max(1, size(u, i)) <= limits[i], 1:N)
end

function _rhs_shift_limits(S)
    # pairedindices clips the two axes to their overlap; its endpoint
    # arithmetic must not overflow before it constructs the iterators.
    any(s -> s <= typemin(Int) || s > typemax(Int), S) && return nothing
    limit = typemax(Int) - Int(maximum(abs, S; init = 0))
    return ntuple(_ -> limit, size(S, 1))
end

"""
    build_rhs_firstpass(sys::FSPSystem)

Return code for the first pass of the RHS function, for the time-dependent
FSP. Goes through all reactions and computes the negative part of the CME
(probability flowing out of states). This is a simple array traversal and
can be done in one go for all reactions.

See also: [`build_rhs`](@ref)
"""
build_rhs_firstpass(sys::FSPSystem) = _build_rhs_firstpass(sys, false)
const _DEFAULT_FIRSTPASS_METHOD = which(build_rhs_firstpass, Tuple{FSPSystem})

function _build_rhs_firstpass(sys::FSPSystem, unchecked)
    isempty(sys.rfs) && return quote end

    read, write = _rhs_accessors(unchecked)
    u_in = :($read(u, idx_in))
    du_in = :($read(du, idx_in))
    first_line = :($write(du, -$u_in * $(sys.rfs[1].expression), idx_in))
    other_lines = (
        :($write(du, $du_in - $u_in * $(rf.expression), idx_in)) for rf in sys.rfs[2:end]
    )

    return quote
        for idx_in in singleindices($(sys.ih), u)
            $first_line
            $(other_lines...)
        end
    end
end

##

"""
    build_rhs_secondpass(sys::FSPSystem)

Return code for the second pass of the RHS function. Goes through
all reactions and computes the positive part of the CME (probability
flowing into states). This requires accessing `du` and `u` at different
locations depending on the net stoichiometries. In order to reduce
random memory access reactions are processed one by one.

See also: [`build_rhs`](@ref)
"""
build_rhs_secondpass(sys::FSPSystem) = _build_rhs_secondpass(sys, nothing, false)
const _DEFAULT_SECONDPASS_METHOD = which(build_rhs_secondpass, Tuple{FSPSystem})

function _build_rhs_secondpass(sys::FSPSystem, S, unchecked)
    isempty(sys.rfs) && return quote end

    isnothing(S) && (S = netstoichmat(sys.rs))
    read, write = _rhs_accessors(unchecked)
    ret = Expr(:block)

    for (i, rf) in enumerate(sys.rfs)
        ex = quote
            for (idx_in, idx_out) in
                pairedindices($(sys.ih), u, $(CartesianIndex(S[:, i]...)))
                $write(du, $read(du, idx_out) + $read(u, idx_in) * $(rf.expression), idx_out)
            end
        end

        append!(ret.args, ex.args)
    end

    return ret
end

##

_uses_default_builder(f, sys::FSPSystem, default_method) = which(f, Tuple{typeof(sys)}) === default_method

function _build_rhs_ex(sys::FSPSystem, build_checked, build_unchecked, hooks)
    header = build_rhs_header(sys)
    checked = build_checked(sys)
    body = checked
    if sys.ih isa DefaultIndexHandler && !isempty(sys.rfs) &&
            all(hook -> _uses_default_builder(hook[1], sys, hook[2]), hooks)
        S = netstoichmat(sys.rs)
        limits = _rhs_shift_limits(S)
        if limits !== nothing
            unchecked = build_unchecked(sys, S)
            guard = GlobalRef(@__MODULE__, :_rhs_inbounds)
            body = :(
                if $guard(u, du, $limits)
                    $unchecked
                else
                    $checked
                end
            )
        end
    end

    ex = :((du, u, p, t) -> $(Expr(:block, header, body)))
    return _unresolve(_flatten(ex))
end

function _build_rhs_transient_body(sys)
    return Expr(:block, build_rhs_firstpass(sys), build_rhs_secondpass(sys))
end

function _build_rhs_transient_unchecked(sys, S)
    return Expr(:block, _build_rhs_firstpass(sys, true), _build_rhs_secondpass(sys, S, true))
end

function build_rhs_ex(sys::FSPSystem)
    return _build_rhs_ex(
        sys, _build_rhs_transient_body, _build_rhs_transient_unchecked,
        ((build_rhs_firstpass, _DEFAULT_FIRSTPASS_METHOD), (build_rhs_secondpass, _DEFAULT_SECONDPASS_METHOD))
    )
end

"""
    build_rhs(sys::FSPSystem)

Builds the function `f(du,u,p,t)` that defines the right-hand side of the CME
for use with DifferentialEquations.jl.
"""
function build_rhs(sys::FSPSystem)
    return @RuntimeGeneratedFunction(build_rhs_ex(sys))
end

##

"""
    Base.convert(::Type{ODEFunction}, sys::FSPSystem)

Return an `ODEFunction` defining the right-hand side of the CME.

Creates an `ODEFunction` for use with `DifferentialEquations`. This is where most of
the work in the package happens; for best performance it is suggested to build an `ODEFunction`
once for a given reaction system and reuse it instead of directly converting
a reaction system to an `ODEProblem` (which implicitly calls this function).
"""
Base.convert(::Type{ODEFunction}, sys::FSPSystem) = ODEFunction{true, SciMLBase.FullSpecialize}(build_rhs(sys))

"""
    SciMLBase.ODEProblem(sys::FSPSystem, u0, tmax[, p])

Return an `ODEProblem` for use in `DifferentialEquations`. This function implicitly
calls `convert(ODEFunction, sys)`. It is usually more efficient to create an `ODEFunction`
first and then use that to create `ODEProblem`s.
"""
function SciMLBase.ODEProblem(sys::FSPSystem, u0, tint, pmap = SciMLBase.NullParameters())
    return ODEProblem(convert(ODEFunction, sys), u0, tint, pmap_to_p(sys, pmap))
end
