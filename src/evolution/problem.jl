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

# A trial stage of a step can lie outside the domain of a formula, as a negative `v` does
# for `ln(v)`, and a large one for the iteration that finds the separation; its tangent is
# then not a number, and the solver rejects the step.  Every `DomainError` is caught, so one
# raised at an accepted state stops the solver with a warning instead of being raised.
function (f::RightHandSide)(u, _, _)
    try
        return tangent(relabeled(f, u), f.scheme)
    catch error
        error isa DomainError || rethrow()
        return u * convert(eltype(u), NaN)
    end
end

"""
    ODEProblem(binary, scheme, tspan; keywords...)

The problem of evolving `binary` under `scheme` over the times `tspan`, for the solvers of
SciMLBase.

The problem is out of place, and its initial value is the state of `binary`.  Its right-hand
side relabels the solver's vector as a state of the same type, makes the binary with that
state and the parameters of `binary`, and returns the [`tangent`](@ref) of `scheme` there.
Where the tangent raises a `DomainError`, as at a trial stage of a step that the solver
would reject, such as one with a negative `v`, or with a `v` so large that the separation
can't be found, the right-hand side is `NaN`, so that an adaptive solver takes a smaller
step.  A `DomainError` at a state that the solver would accept is turned into `NaN` as well,
so the solver then stops with a warning, and the error itself is not raised.
The keywords are those of SciMLBase's `ODEProblem`, such as `callback`.
[`orbital_evolution`](@ref) solves such a problem with its own conditions and defaults; this
is the problem by itself, for other solvers and other callbacks.
"""
function SciMLBase.ODEProblem(binary::Binary, scheme::Scheme, tspan; keywords...)
    f = RightHandSide(binary, scheme)
    return SciMLBase.ODEProblem{false}(f, binary.state, tspan; keywords...)
end
