# `ODEProblem`s

# The right-hand side of the problem of evolving `binary` under `scheme`, which the solver
# calls as `f(u, p, t)`.
struct RightHandSide{B<:Binary,S<:Scheme}
    binary::B
    scheme::S
end

# The solver's vector `u` as a state of the type `S`, with the number type of `u`, and as
# the binary whose state that is, with the parameters of the initial binary.
function relabeled(::Type{S}, u::StaticArrays.StaticVector) where {S<:BinaryState}
    return StaticArrays.similar_type(S, eltype(u))(Tuple(u))
end
function relabeled(f::RightHandSide{<:Binary{S}}, u) where {S}
    return Binary(relabeled(S, u), f.binary.parameters)
end

(f::RightHandSide)(u, _, _) = tangent(relabeled(f, u), f.scheme)

"""
    ODEProblem(binary, scheme, tspan; keywords...)

The problem of evolving `binary` under `scheme` over the times `tspan`, for the solvers of
SciMLBase.

The problem is out of place, and its initial value is the state of `binary`.  Its
right-hand side relabels the solver's vector as a state of the same type, makes the binary
with that state and the parameters of `binary`, and returns the [`tangent`](@ref) of
`scheme` there.  The keywords are those of SciMLBase's `ODEProblem`, such as `callback`.
[`orbital_evolution`](@ref) solves such a problem with its own conditions and defaults;
this is the problem by itself, for other solvers and other callbacks.
"""
function SciMLBase.ODEProblem(binary::Binary, scheme::Scheme, tspan; keywords...)
    f = RightHandSide(binary, scheme)
    return SciMLBase.ODEProblem{false}(f, binary.state, tspan; keywords...)
end
