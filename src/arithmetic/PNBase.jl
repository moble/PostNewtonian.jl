# The arithmetic of a formula, which keeps exact numbers exact.

"""
    PNBase

A module containing the arithmetic of a formula, used by `@formulas` modules in place of
`Base`'s arithmetic.

Using this arithmetic, a formula can be typed as printed in its paper, so its numbers are
exact: `35 / 12` is a rational, and `4π`, `ln(2)`, and `√(15 / 14)` are
[`PNBase.Exact`](@ref) numbers.  The operations of this module keep such a number exact
until it is combined with an inexact one, such as a number from a `Binary`'s state, and then
evaluate it in the number type of that one.  The arithmetic of integers and rationals is
checked for overflow, and a result too large for a machine integer, such as `25!`, is kept
as an `Exact` number too, so the size of an exact number has no limit.  A value too large
for the number type in which it is evaluated raises an error.  Two inexact numbers are
combined by Julia's own operations.
"""
baremodule PNBase

using Base: Base, @inline, AbstractArray, AbstractFloat, AbstractIrrational, Complex
using Base: Integer, Rational, Val, denominator, imag, numerator, real
using Base: !, !=, <, ==, >, iseven, isodd, max, min, ÷, ≤, ≥
using LinearAlgebra: ×, ⋅
using ..PostNewtonian: numbertype

export +, -, *, /, ^, √, ∛, ln, exp, conj, ⋅, ×, doublefactorial
export !, !=, <, ==, >, factorial, iseven, isodd, max, min, ÷, ≤, ≥

"""
    Exact(operation, arguments)

An exact number that has no exact machine representation, such as `4π`, `ln(2)`, or
`√(15 / 14)`, or that is too large for a machine integer, such as `25!`: the result of
`operation` on the exact numbers `arguments`.

It is a recipe.  [`PNBase.inexact`](@ref) carries it out in a number type, by evaluating
each of the arguments in that type and applying the operation.  Where the value in a type
of floats is infinite or not a number, the type cannot hold it, and an `OverflowError` is
raised.
"""
struct Exact{F,A<:Tuple}
    operation::F
    arguments::A
end

function Base.show(io::Base.IO, x::Exact)
    Base.print(io, x.operation, "(")
    Base.join(io, x.arguments, ", ")
    return Base.print(io, ")")
end
function Base.show(io::Base.IO, x::Exact{<:Base.Fix2})
    return Base.print(io, x.operation.f, "(", x.arguments[1], ", ", x.operation.x, ")")
end

# The three kinds of operand.  The arithmetic of a closed number is exact already, an open
# number needs a number type to be evaluated in, and everything else is inexact.  An array
# of closed numbers, such as the unit vector `SVector(0, 0, 1)`, is closed as well.
struct Closed end
struct Open end
struct Inexact end
const ExactKind = Union{Closed,Open}
const ClosedNumber = Union{Integer,Rational,Complex{<:Integer},Complex{<:Rational}}
@inline kind(::Union{ClosedNumber,AbstractArray{<:ClosedNumber}}) = Closed()
@inline kind(::Union{AbstractIrrational,Exact}) = Open()
@inline kind(::Any) = Inexact()

"""
    inexact(T, x)

The exact number `x` in the number type `T`.  An array of exact numbers is converted
element by element, and an inexact `x` is returned as it is.

A rational is converted as `T(numerator) / T(denominator)`, and not by Julia's promotion,
which for some number types makes a `BigFloat` when the code runs.  The value of an
irrational constant or of a [`PNBase.Exact`](@ref) number is a pure function of `T` and `x`,
so whenever `T` is a [bits type](@extref Base.isbitstype), the compiler is told that it may
compute the value once, when the code is compiled.
"""
@inline inexact(::Type, x) = x
@inline inexact(::Type{T}, x::Integer) where {T} = T(x)
@inline function inexact(::Type{T}, x::Rational) where {T}
    return Base.:/(T(numerator(x)), T(denominator(x)))
end
@inline function inexact(::Type{T}, x::Complex{<:Union{Integer,Rational}}) where {T}
    return Complex(inexact(T, real(x)), inexact(T, imag(x)))
end
@inline function inexact(::Type{T}, x::AbstractArray{<:ClosedNumber}) where {T}
    return Base.map(element -> inexact(T, element), x)
end
@inline function inexact(::Type{T}, x::Union{AbstractIrrational,Exact}) where {T}
    return Base.isbitstype(T) ? folded(T, x) : evaluated(T, x)
end

Base.@assume_effects :foldable folded(::Type{T}, x) where {T} = evaluated(T, x)
@inline evaluated(::Type{T}, x::AbstractIrrational) where {T} = Base.convert(T, x)
@inline function evaluated(::Type{T}, x::Exact{F,<:Tuple{Any}}) where {T,F}
    return finite(x.operation(inexact(T, x.arguments[1])), x)
end
@inline function evaluated(::Type{T}, x::Exact{F,<:Tuple{Any,Any}}) where {T,F}
    return finite(x.operation(inexact(T, x.arguments[1]), inexact(T, x.arguments[2])), x)
end

# The value of the recipe `x`.  A float that is infinite or not a number cannot hold that
# value, so it raises an error.  Other number types, such as dual numbers, are not checked.
@inline finite(value, x) = value
@inline function finite(value::Union{AbstractFloat,Complex{<:AbstractFloat}}, x)
    Base.isfinite(value) && return value
    message =
        "\nAn exact number of a formula is too large for the number\n" *
        "type of the binary.  A type with a wider range, such as\n" *
        "`BigFloat`, can hold it.\n" *
        "Got `$x`.\n" *
        "See the docstring of `PNBase.Exact`."
    return Base.throw(Base.OverflowError(message))
end

# An exact number as it meets an inexact one.  Julia combines an integer with any number
# exactly, so an integer stays as it is; anything else takes the other's number type.
@inline meeting(x::Union{Integer,Complex{<:Integer}}, other) = x
@inline meeting(x, other) = inexact(numbertype(other), x)

@inline +(a, b) = combined(Base.:+, kind(a), kind(b), a, b)
@inline -(a, b) = combined(Base.:-, kind(a), kind(b), a, b)
@inline *(a, b) = combined(Base.:*, kind(a), kind(b), a, b)
@inline /(a, b) = combined(Base.:/, kind(a), kind(b), a, b)
@inline +(a, b, c, more...) = Base.afoldl(+, +(+(a, b), c), more...)
@inline *(a, b, c, more...) = Base.afoldl(*, *(*(a, b), c), more...)
@inline +(a) = a
@inline -(a) = negated(kind(a), a)

@inline combined(operation::F, ::Inexact, ::Inexact, a, b) where {F} = operation(a, b)
@inline function combined(operation::F, ::ExactKind, ::Inexact, a, b) where {F}
    return operation(meeting(a, b), b)
end
@inline function combined(operation::F, ::Inexact, ::ExactKind, a, b) where {F}
    return operation(a, meeting(b, a))
end
@inline function combined(operation::F, ::ExactKind, ::ExactKind, a, b) where {F}
    return Exact(operation, (a, b))
end
@inline function combined(operation::F, ::Closed, ::Closed, a, b) where {F}
    return exactly(Exact(operation, (a, b)))
end

"""
    exactly(x::Exact)

The value of the recipe `x`, whose arguments are closed numbers, as a closed number, or `x`
itself where that value overflows a machine integer.

Julia's checked arithmetic computes the value, and an `OverflowError` leaves the recipe as
it is, to be evaluated in the number type of the binary like any open number.  The
arguments are constants of a formula, so the compiler is told that it may compute the value
once, when the code is compiled, and the type of the result is then known.  An array is
not such a constant, so arithmetic with an array raises the error instead.
"""
Base.@assume_effects :foldable function exactly(
    x::Exact{F,<:Tuple{Vararg{ClosedNumber}}}
) where {F}
    try
        return closed(x.operation, x.arguments...)
    catch error
        error isa Base.OverflowError || Base.rethrow()
        return x
    end
end
@inline exactly(x::Exact) = closed(x.operation, x.arguments...)

# Rational arithmetic is checked for overflow, and that of complex integers and of arrays of
# integers is not, so each of those is made rational first.
@inline checkable(x) = x
@inline checkable(x::Complex{<:Integer}) = Base.://(x, 1)
@inline checkable(x::AbstractArray{<:Union{Integer,Complex{<:Integer}}}) = Base.://(x, 1)

@inline closed(operation::F, a, b) where {F} = operation(checkable(a), checkable(b))
@inline closed(::typeof(Base.:/), a, b) = Base.://(checkable(a), checkable(b))
@inline closed(::typeof(Base.:+), a::Integer, b::Integer) = Base.checked_add(a, b)
@inline closed(::typeof(Base.:-), a::Integer, b::Integer) = Base.checked_sub(a, b)
@inline closed(::typeof(Base.:*), a::Integer, b::Integer) = Base.checked_mul(a, b)
@inline closed(::typeof(Base.:-), a) = Base.:-(checkable(a))
@inline closed(::typeof(Base.:-), a::Integer) = Base.checked_neg(a)
@inline closed(power::Base.Fix2{typeof(Base.:^)}, a) = Base.:^(Base.://(a, 1), power.x)

@inline negated(::Inexact, a) = Base.:-(a)
@inline negated(::Open, a) = Exact(Base.:-, (a,))
@inline negated(::Closed, a) = exactly(Exact(Base.:-, (a,)))

@inline √(a) = applied(Base.sqrt, kind(a), a)
@inline ∛(a) = applied(Base.cbrt, kind(a), a)
@inline ln(a) = applied(Base.log, kind(a), a)
@inline exp(a) = applied(Base.exp, kind(a), a)
@inline conj(a) = applied(Base.conj, kind(a), a)

@inline applied(f::F, ::Inexact, a) where {F} = f(a)
@inline applied(f::F, ::ExactKind, a) where {F} = Exact(f, (a,))
@inline applied(::typeof(Base.conj), ::Closed, a) = Base.conj(a)

@inline ^(a, b) = raised(kind(a), kind(b), a, b)
@inline Base.literal_pow(::typeof(^), a, p::Val) = raised(kind(a), a, p)

@inline raised(::Inexact, ::Inexact, a, b) = Base.:^(a, b)
@inline raised(::Inexact, ::Closed, a, b::Integer) = Base.:^(a, b)
@inline raised(::Inexact, ::Closed, a, b::Rational) = root(a, b)
@inline raised(::Inexact, ::Open, a, b) = Base.:^(a, inexact(numbertype(a), b))
@inline raised(::ExactKind, ::Inexact, a, b) = Base.:^(inexact(numbertype(b), a), b)
@inline raised(::ExactKind, ::Open, a, b) = Exact(Base.:^, (a, b))

# An exponent that is an integer or a rational stays one: it is part of the operation, and
# not an argument, which would be evaluated in the number type.
@inline raised(::ExactKind, ::Closed, a, b::Integer) = Exact(Base.Fix2(Base.:^, b), (a,))
@inline raised(::ExactKind, ::Closed, a, b::Rational) = Exact(Base.Fix2(root, b), (a,))
@inline function raised(::Closed, ::Closed, a, b::Integer)
    return exactly(Exact(Base.Fix2(Base.:^, b), (a,)))
end

# A literal exponent, as in `x^2`, stays in a type, so the power of a term is known when
# the code is compiled.
@inline raised(::Inexact, a, p::Val) = Base.literal_pow(Base.:^, a, p)
@inline raised(exact::ExactKind, a, ::Val{p}) where {p} = raised(exact, Closed(), a, p)

"""
    root(a, r)

The power `r` of the inexact number `a`, where `r` is a rational.

A denominator of 2 or 3 takes the square root or the cube root and then a whole power, so
that the power of a term stays a whole number.  Any other denominator takes the power in
floating point.
"""
@inline function root(a, r::Rational)
    n = numerator(r)
    d = denominator(r)
    d == 1 && return Base.:^(a, n)
    d == 2 && return whole(Base.sqrt(a), n)
    d == 3 && return whole(Base.cbrt(a), n)
    return Base.:^(a, Base.:/(numbertype(a)(n), d))
end
@inline whole(a, n) = n == 1 ? a : Base.:^(a, n)

"""
    factorial(n)

The factorial ``n! = n (n - 1) ⋯ 1`` of an integer, with ``0! = 1``.  It is exact, and where
it overflows a machine integer it is kept as a recipe, evaluated in the number type of the
binary.
"""
@inline factorial(n::Integer) = exactly(Exact(factorial, (n,)))
@inline closed(::typeof(factorial), n::Integer) = Base.factorial(n)

"""
    doublefactorial(n)

The double factorial ``n!! = n (n - 2) (n - 4) ⋯`` of an integer, which ends at 1 or 2, with
``0!! = (-1)!! = 1``.  It is exact, and where it overflows a machine integer it is kept as a
recipe, evaluated in the number type of the binary.
"""
@inline doublefactorial(n::Integer) = exactly(Exact(doublefactorial, (n,)))

Base.@assume_effects :terminates_locally function closed(
    ::typeof(doublefactorial), n::Integer
)
    n ≥ -1 || Base.throw(
        Base.DomainError(
            n,
            """
            The double factorial is defined for integers n ≥ -1.
            See the docstring of `doublefactorial`.""",
        )
    )
    result = Base.one(n)
    while n > 1
        result = Base.checked_mul(result, n)
        n = Base.checked_sub(n, 2)
    end
    return result
end

# The value of a recipe of a factorial, as the product of its factors in the number type of
# its argument.
function factorial(x)
    result = Base.one(x)
    while x > 1
        result = Base.:*(result, x)
        x = Base.:-(x, 1)
    end
    return result
end
function doublefactorial(x)
    result = Base.one(x)
    while x > 1
        result = Base.:*(result, x)
        x = Base.:-(x, 2)
    end
    return result
end

end # baremodule PNBase
