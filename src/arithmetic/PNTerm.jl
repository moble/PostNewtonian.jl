# One term of a series in `1/c`: a coefficient and its power of `1/c`.

"""
    PNTerm{O,k}(coefficient)

One term of a series in `1/c`: the coefficient of `1/c^k`, in a series that is truncated at
the PN order `O`.

The order is a `Rational{Int}`, and `1//0` is the order at which no term is dropped.  The
power `k` is an `Int`, and it is negative for a power of `c`.  The coefficient is a number
or an array of numbers.

A term keeps its coefficient whatever its power, because a later factor may lower the power:
at 1PN, `x^2` has the power 4, which is beyond the order, and `c^2 * x^2` has the power 2.
A term is dropped only where it is added to something, which makes a [`PNExpansion`](@ref).

The product and the ratio of terms are terms, and so are a whole power of a term and the
square root or the cube root of a term whose power the root divides.  The logarithm of a
term is the logarithm of its coefficient, which is an ordinary number, so `x^4 * log(x)` has
the power of `x^4`.  Where two terms have different orders, the result has the higher.
"""
struct PNTerm{O,k,C}
    coefficient::C

    function PNTerm{O,k,C}(coefficient) where {O,k,C}
        (O isa Rational{Int} && k isa Int) || throw(
            ArgumentError(
                "\nThe first parameter of a term should be its PN order, as a\n" *
                "`Rational{Int}`, and the second should be its power of 1/c,\n" *
                "as an `Int`.\n" *
                "Got `$(repr(O))` and `$(repr(k))`.\n" *
                "See the docstring of `PNTerm`.",
            ),
        )
        return new{O,k,C}(coefficient)
    end
end
PNTerm{O,k}(coefficient::C) where {O,k,C} = PNTerm{O,k,C}(coefficient)

# What a coefficient may be, and so what a term or a series may be combined with.
const Coefficient = Union{Number,AbstractArray}

numbertype(::Type{<:PNTerm{O,k,C}}) where {O,k,C} = numbertype(C)

function Base.show(io::IO, term::PNTerm{O,k}) where {O,k}
    return print(io, "(", term.coefficient, ")/c^", k)
end

# The products of a formula, each of which is linear in both factors, so the powers add.
for product ∈ (:(Base.:*), :(LinearAlgebra.dot), :(LinearAlgebra.cross))
    @eval begin
        function $product(a::PNTerm{O₁,k₁}, b::PNTerm{O₂,k₂}) where {O₁,k₁,O₂,k₂}
            return PNTerm{max(O₁, O₂),k₁ + k₂}($product(a.coefficient, b.coefficient))
        end
        function $product(a::PNTerm{O,k}, b::Coefficient) where {O,k}
            return PNTerm{O,k}($product(a.coefficient, b))
        end
        function $product(a::Coefficient, b::PNTerm{O,k}) where {O,k}
            return PNTerm{O,k}($product(a, b.coefficient))
        end
    end
end

function Base.:/(a::PNTerm{O₁,k₁}, b::PNTerm{O₂,k₂}) where {O₁,k₁,O₂,k₂}
    return PNTerm{max(O₁, O₂),k₁ - k₂}(a.coefficient / b.coefficient)
end
Base.:/(a::PNTerm{O,k}, b::Number) where {O,k} = PNTerm{O,k}(a.coefficient / b)
Base.:/(a::Coefficient, b::PNTerm{O,k}) where {O,k} = PNTerm{O,-k}(a / b.coefficient)
Base.inv(a::PNTerm{O,k}) where {O,k} = PNTerm{O,-k}(inv(a.coefficient))

Base.:+(a::PNTerm) = a
Base.:-(a::PNTerm{O,k}) where {O,k} = PNTerm{O,k}(-a.coefficient)
Base.conj(a::PNTerm{O,k}) where {O,k} = PNTerm{O,k}(conj(a.coefficient))

# A literal exponent, as in `x^2`, is in the type of the `Val`, so the type of the result
# is known when the code is compiled.
function Base.literal_pow(::typeof(^), a::PNTerm{O,k}, ::Val{p}) where {O,k,p}
    return PNTerm{O,k * p}(Base.literal_pow(^, a.coefficient, Val(p)))
end
Base.@constprop :aggressive function Base.:^(a::PNTerm{O,k}, p::Integer) where {O,k}
    return PNTerm{O,k * p}(a.coefficient^p)
end

# The power may be a ratio, as in `x^(3//2)`, which is a root and then a whole power.
Base.@constprop :aggressive Base.:^(a::PNTerm, p::Rational) = PNBase.root(a, p)

function Base.sqrt(a::PNTerm{O,k}) where {O,k}
    iseven(k) || throw(
        ArgumentError(
            "\nThe square root of a term in 1/c^$k is not a term of a\n" *
            "series in 1/c, because $k is odd.\n" *
            "See the docstring of `PNTerm`.",
        ),
    )
    return PNTerm{O,k ÷ 2}(sqrt(a.coefficient))
end

function Base.cbrt(a::PNTerm{O,k}) where {O,k}
    k % 3 == 0 || throw(
        ArgumentError(
            "\nThe cube root of a term in 1/c^$k is not a term of a\n" *
            "series in 1/c, because $k is not a multiple of 3.\n" *
            "See the docstring of `PNTerm`.",
        ),
    )
    return PNTerm{O,k ÷ 3}(cbrt(a.coefficient))
end

Base.log(a::PNTerm) = log(a.coefficient)
