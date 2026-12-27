# `Derivative` and `rate`, the two derivatives of a quantity, which share one mechanism.

"""
    Derivative(q, variable)

The partial derivative of the PN expression `q` with respect to a variable that the state
stores, with the other stored numbers held fixed.

The result is itself a PN expression, with a value and a series, so it is named with
[`@pn_expression`](@ref), as in `@pn_expression ℰ′ = Derivative(ℰ, v)`, and it is printed
as `Derivative(ℰ, v)`.  Its value is one evaluation of `q` on the binary whose stored
`variable` is a dual number of ForwardDiff, and its series is the series of `q`, evaluated
in the same way, with the derivative of each coefficient.  Its series are truncated at the
order of `q`, and they are complete through the same order.  If the state does not store
the variable, this produces an error.  A derivative of a variable is not written yet.

The dual numbers have a tag of the package's own, so a derivative is correct inside a
computation that is differentiated with dual numbers of the caller's own, and so is a
derivative of a derivative.
"""
struct Derivative{q,variable} <: PNExpression end
Derivative(q::PNExpression, variable::Variable) = Derivative{q,variable}()

order_name(::Derivative{q}) where {q} = order_name(q)
function complete_order(::Derivative{q}, spins::Type, orbit::Type) where {q}
    return complete_order(q, spins, orbit)
end
c⁻¹exponent(::Derivative{q}) where {q} = c⁻¹exponent(q)
dimension(::Derivative{q,variable}) where {q,variable} = dimension(q) / dimension(variable)

function Base.show(io::IO, ::Derivative{q,variable}) where {q,variable}
    return print(io, "Derivative(", q, ", ", variable, ")")
end

# The tag of the dual numbers of a derivative.  `N` counts the derivatives that are taken
# one inside another, so that each has a tag of its own.
struct DerivativeTag{N} end

# The dual numbers of a derivative are outside those of any other tag that they meet, and
# those of a derivative inside another are outside those of the other.
ForwardDiff.:≺(::Type, ::Type{<:DerivativeTag}) = true
ForwardDiff.:≺(::Type{<:DerivativeTag}, ::Type) = false
ForwardDiff.:≺(::Type{DerivativeTag{M}}, ::Type{DerivativeTag{N}}) where {M,N} = M < N

# The tag of a derivative that is taken on numbers of the type `T`.
derivative_tag(::Type) = DerivativeTag{1}
function derivative_tag(::Type{<:ForwardDiff.Dual{DerivativeTag{N}}}) where {N}
    return DerivativeTag{N + 1}
end
derivative_tag(::Type{<:ForwardDiff.Dual{T,V}}) where {T,V} = derivative_tag(V)

# The value of a derivative, or its series where the reducer keeps them: `q` is evaluated
# once on dual numbers, and the derivative is read from what it gives.
function formula(d::Derivative{q}, binary::Binary, approximation, reducer::R) where {q,R}
    T = derivative_tag(numbertype(binary))
    return partial(T, value(q, seeded(binary, d, T), approximation, reducer))
end

# The binary whose stored variable of `d` is a dual number of the tag `T` with a unit
# derivative, and whose other stored numbers are dual numbers with zero derivatives.
function seeded(
    binary::Binary{S}, d::Derivative{q,variable}, ::Type{T}
) where {S,q,variable,T}
    isstored(variable, S) || throw(
        ArgumentError(
            "\nA derivative must be taken with respect to a variable that\n" *
            "the state of the binary stores, with the other stored\n" *
            "numbers held fixed, and this state does not store that\n" *
            "variable.\n" *
            "Derivative: `$d`\n" *
            "State: `$S`\n" *
            "See the docstring of `Derivative`.",
        ),
    )
    name = nameof(variable)
    state = binary.state
    numbers = ntuple(Val(length(state))) do i
        x = state[i]
        return ForwardDiff.Dual{T}(x, fieldname(S, i) === name ? one(x) : zero(x))
    end
    return Binary(StaticArrays.similar_type(S, eltype(numbers))(numbers), binary.parameters)
end

# The derivative that the dual numbers of the tag `T` give in a value: in a real number, in
# each part of a complex number, and in each coefficient of a series.  A value without them
# has the derivative zero.
partial(::Type{T}, x::Real) where {T} = ForwardDiff.partials(T, x, 1)
partial(::Type{T}, z::Complex) where {T} = complex(partial(T, real(z)), partial(T, imag(z)))
partial(::Type{T}, s::LinearSeries) where {T} = LinearSeries(partial(T, s.series))
function partial(::Type{T}, s::PNExpansion{O,V}) where {T,O,V}
    coefficients = series_map(coefficient -> partial(T, coefficient), s.coefficients)
    return PNExpansion{O,typeof(partial(T, zero(V)))}(coefficients)
end

"""
    rate(q, binary, approximation, direction)

The derivative of the quantity `q` along a direction in the space of states, which is given
in the layout of a state.

Along the [`tangent`](@ref) of a scheme this is a derivative with respect to time.
"""
function rate end
