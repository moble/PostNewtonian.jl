# A truncated series in `1/c`, and the operations on series.

"""
    PNExpansion{O,V}(coefficients)

A series in `1/c` that is truncated at the PN order `O`, and whose value has the type `V`.

`coefficients` is a tuple whose entry `k + 1` is the coefficient of `1/c^k`, or
[`NoTerm`](@ref)`()` where the series has no such term.  The series starts at the power 0,
which is its leading term, and a term beyond the order is not in the tuple at all, so
dropping it costs nothing when the code runs.  The order is a `Rational{Int}`, and `1//0` is
the order at which no term is dropped.

The sum of a [`PNTerm`](@ref) and a term, a number, or a series is a series, and so are the
sum, the difference, the product, a whole power, the ratio, and the reciprocal of series.
A ratio or a reciprocal has infinitely many terms.  It is carried to the order `O`, or, at
the order `1//0`, to the highest power that is present in its operands.  Where two operands
have different orders, the result has the higher, so that no term is lost.

`sum` gives the value of the series, which is the sum of its coefficients, as a `V`.  `V` is
the type that the value would have if no term were dropped, so the value has the same type
at every order.  A series whose one complex term is beyond the order has a complex sum, and
a series of vectors that has no term left has the zero vector for its sum.  The zero of `V`
therefore has to follow from the type alone, as that of a number or of an `SVector` does.
"""
struct PNExpansion{O,V,C<:Tuple}
    coefficients::C

    function PNExpansion{O,V,C}(coefficients) where {O,V,C<:Tuple}
        (O isa Rational{Int} && V isa Type) || throw(
            ArgumentError(
                "\nThe first parameter of a series should be its PN order, as a\n" *
                "`Rational{Int}`, and the second should be the type of its\n" *
                "value.\n" *
                "Got `$(repr(O))` and `$(repr(V))`.\n" *
                "See the docstring of `PNExpansion`.",
            ),
        )
        n = fieldcount(C)
        (n == 0 || fieldtype(C, n) !== NoTerm) || throw(
            ArgumentError(
                "\nThe coefficients of a series should end with a term, not\n" *
                "with `NoTerm()`.\n" *
                "See the docstring of `PNExpansion`.",
            ),
        )
        n ≤ kept(O, n) || throw(
            ArgumentError(
                "\nA series of the PN order $O was given a coefficient of the\n" *
                "power $(n - 1) of 1/c, but it keeps only the powers through twice\n" *
                "its order.\n" *
                "See the docstring of `PNExpansion`.",
            ),
        )
        return new{O,V,C}(coefficients)
    end
end
PNExpansion{O,V}(coefficients::C) where {O,V,C<:Tuple} = PNExpansion{O,V,C}(coefficients)

# How many of the first `n` powers of `1/c` a series of the order `O` keeps.  The order
# `1//0` keeps them all; it is never doubled, because twice it is not a whole number.
kept(O, n) = isinf(O) ? n : min(n, 2numerator(O) ÷ denominator(O) + 1)

# The type of what `operation` gives on values of the types `A` and `B`.  It is found on
# their zeros, which the compiler may do while it compiles the call.
Base.@assume_effects :foldable function valuetype(
    operation::F, ::Type{A}, ::Type{B}
) where {F,A,B}
    return typeof(operation(zero(A), zero(B)))
end

# A divisor is a one, because the ratio of two zeros is an error for some types.
Base.@assume_effects :foldable function valuetype(
    ::typeof(/), ::Type{A}, ::Type{B}
) where {A,B}
    return typeof(zero(A) / one(B))
end
Base.@assume_effects :foldable function valuetype(::typeof(inv), ::Type{A}) where {A}
    return typeof(inv(one(A)))
end

# A number that becomes a coefficient by itself, in the number type `T`.
coefficient(::Type{T}, x::Real) where {T} = convert(T, x)
coefficient(::Type{T}, x::Complex) where {T} = convert(Complex{T}, x)
coefficient(::Type, x) = x

# A number beside a series, as a series of the same order whose one term has the power 0.
# The number is in the number type of the two.
function beside(x::Coefficient, ::PNExpansion{O,V}) where {O,V}
    leading = coefficient(promote_type(numbertype(V), numbertype(x)), x)
    return PNExpansion{O,typeof(leading)}((leading,))
end

# A term or a series as a series of the order `O`, which is not below its own.
function PNExpansion(a::PNExpansion{O,V,C}, ::Val{O′}) where {O,V,C,O′}
    return PNExpansion{O′,V,C}(a.coefficients)
end
function PNExpansion(a::PNTerm{O,k,C}, ::Val{O′}) where {O,k,C,O′}
    k < 0 && throw(
        ArgumentError(
            "\nA term with the power $(-k) of c cannot be added to a series,\n" *
            "because a series starts at its leading term, which has the\n" *
            "power 0.\n" *
            "See the docstring of `PNExpansion`.",
        ),
    )
    kept(O′, k + 1) ≤ k && return PNExpansion{O′,C}(())
    return PNExpansion{O′,C}((ntuple(Returns(NoTerm()), Val(k))..., a.coefficient))
end
PNExpansion(a::PNTerm{O}) where {O} = PNExpansion(a, Val(O))

const Series{O} = Union{PNTerm{O},PNExpansion{O}}

numbertype(::Type{<:PNExpansion{O,V}}) where {O,V} = numbertype(V)

function Base.show(io::IO, series::PNExpansion{O}) where {O}
    print(io, "PNExpansion{", O, "}(")
    for (i, coefficient) ∈ enumerate(series.coefficients)
        coefficient isa NoTerm && continue
        print(io, "(", coefficient, ")/c^", i - 1, " + ")
    end
    return print(io, isinf(O) ? "⋯)" : "𝒪(1/c^$(kept(O, typemax(Int)))))")
end

function combination(
    operation::F, a::PNExpansion{O,V₁}, b::PNExpansion{O,V₂}
) where {F,O,V₁,V₂}
    coefficients = series_combination(operation, a.coefficients, b.coefficients)
    return PNExpansion{O,valuetype(operation, V₁, V₂)}(coefficients)
end

for operation ∈ (:+, :-)
    @eval begin
        function Base.$operation(a::Series{O₁}, b::Series{O₂}) where {O₁,O₂}
            O = Val(max(O₁, O₂))
            return combination($operation, PNExpansion(a, O), PNExpansion(b, O))
        end
        function Base.$operation(a::Series{O}, b::Coefficient) where {O}
            series = PNExpansion(a, Val(O))
            return combination($operation, series, beside(b, series))
        end
        function Base.$operation(a::Coefficient, b::Series{O}) where {O}
            series = PNExpansion(b, Val(O))
            return combination($operation, beside(a, series), series)
        end
    end
end

Base.:+(a::PNExpansion) = a
Base.:-(a::PNExpansion{O,V}) where {O,V} = PNExpansion{O,V}(series_map(-, a.coefficients))
function Base.conj(a::PNExpansion{O,V}) where {O,V}
    return PNExpansion{O,V}(series_map(conj, a.coefficients))
end
Base.sum(a::PNExpansion{O,V}) where {O,V} = series_total(a.coefficients, V)

# A series with each coefficient put through `f`, which multiplies or divides it by one
# number, so that the value of the series then has the type `V`.
function scaled(f::F, a::PNExpansion{O}, ::Type{V}) where {F,O,V}
    return PNExpansion{O,V}(series_map(f, a.coefficients))
end

# A series whose terms are moved by `k` powers, as by a factor with the power `k`, and
# truncated at the order `O`.
function shifted(a::PNExpansion{O′,V,C}, ::Val{O}, ::Val{k}) where {O′,V,C,O,k}
    n = Val(kept(O, fieldcount(C) + k))
    return PNExpansion{O,V}(series_shift(a.coefficients, Val(k), n))
end

for product ∈ (:(Base.:*), :(LinearAlgebra.dot), :(LinearAlgebra.cross))
    @eval begin
        function $product(
            a::PNExpansion{O₁,V₁,A}, b::PNExpansion{O₂,V₂,B}
        ) where {O₁,V₁,A,O₂,V₂,B}
            O = max(O₁, O₂)
            n = Val(kept(O, fieldcount(A) + fieldcount(B) - 1))
            coefficients = series_product($product, a.coefficients, b.coefficients, n)
            return PNExpansion{O,valuetype($product, V₁, V₂)}(coefficients)
        end
        function $product(a::PNExpansion{O,V}, b::B) where {O,V,B<:Coefficient}
            return scaled(Base.Fix2($product, b), a, valuetype($product, V, B))
        end
        function $product(a::A, b::PNExpansion{O,V}) where {A<:Coefficient,O,V}
            return scaled(Base.Fix1($product, a), b, valuetype($product, A, V))
        end
        function $product(a::PNExpansion{O₁,V}, b::PNTerm{O₂,k,B}) where {O₁,V,O₂,k,B}
            scaling = Base.Fix2($product, b.coefficient)
            scaled_series = scaled(scaling, a, valuetype($product, V, B))
            return shifted(scaled_series, Val(max(O₁, O₂)), Val(k))
        end
        function $product(a::PNTerm{O₁,k,A}, b::PNExpansion{O₂,V}) where {O₁,k,A,O₂,V}
            scaling = Base.Fix1($product, a.coefficient)
            scaled_series = scaled(scaling, b, valuetype($product, A, V))
            return shifted(scaled_series, Val(max(O₁, O₂)), Val(k))
        end
    end
end

# How many powers a ratio of series is carried to, where the longer operand has `n`.
carried(O, n) = isinf(O) ? n : kept(O, typemax(Int))

function Base.:/(a::PNExpansion{O,V}, b::B) where {O,V,B<:Number}
    return scaled(Base.Fix2(/, b), a, valuetype(/, V, B))
end
function Base.:/(a::PNExpansion{O₁,V}, b::PNTerm{O₂,k,B}) where {O₁,V,O₂,k,B}
    scaled_series = scaled(Base.Fix2(/, b.coefficient), a, valuetype(/, V, B))
    return shifted(scaled_series, Val(max(O₁, O₂)), Val(-k))
end
function Base.:/(a::PNExpansion{O₁,V₁,A}, b::PNExpansion{O₂,V₂,B}) where {O₁,V₁,A,O₂,V₂,B}
    O = max(O₁, O₂)
    n = Val(carried(O, max(fieldcount(A), fieldcount(B))))
    coefficients = series_ratio(a.coefficients, b.coefficients, n)
    return PNExpansion{O,valuetype(/, V₁, V₂)}(coefficients)
end
Base.:/(a::Coefficient, b::PNExpansion) = beside(a, b) / b
function Base.:/(a::PNTerm{O₁}, b::PNExpansion{O₂}) where {O₁,O₂}
    return PNExpansion(a, Val(max(O₁, O₂))) / b
end
function Base.inv(a::PNExpansion{O,V,C}) where {O,V,C}
    n = Val(carried(O, fieldcount(C)))
    return PNExpansion{O,valuetype(inv, V)}(series_reciprocal(a.coefficients, n))
end

# A whole power of a series, by repeated multiplication.  The exponent is in the type of
# the `Val`, so the type of the result is known when the code is compiled.
power(a::PNExpansion{O,V}, ::Val{0}) where {O,V} = PNExpansion{O,V}((one(V),))
power(a::PNExpansion, ::Val{1}) = a
function power(a::PNExpansion, ::Val{p}) where {p}
    return p < 0 ? power(inv(a), Val(-p)) : a * power(a, Val(p - 1))
end
Base.literal_pow(::typeof(^), a::PNExpansion, p::Val) = power(a, p)
Base.@constprop :aggressive Base.:^(a::PNExpansion, p::Integer) = power(a, Val(Int(p)))

"""
    terms(series, first, last)
    terms(series, orders)

The terms of a series from the PN order `first` through the PN order `last`, or those whose
PN orders are in the tuple `orders`.  The rest are dropped.

An order is a multiple of one half, counted from the leading term, so `terms(series, 3 / 2,
2)` keeps the powers 3 and 4 of `1/c`.  The orders may also be given as `Val`s, which is how
a formula gives them, so that the terms kept are known when the code is compiled.
"""
function terms(a::PNExpansion{O,V}, ::Val{chosen}) where {O,V,chosen}
    powers = Val(map(power_of_order, chosen))
    return PNExpansion{O,V}(series_selection(a.coefficients, powers))
end
function terms(a::PNExpansion{O,V}, ::Val{first}, ::Val{last}) where {O,V,first,last}
    powers = Val(power_of_order(first):power_of_order(last))
    return PNExpansion{O,V}(series_selection(a.coefficients, powers))
end
terms(a::PNTerm, selection::Val...) = terms(PNExpansion(a), selection...)
Base.@constprop :aggressive function terms(a::Series, orders::Tuple)
    return terms(a, Val(map(Rational{Int}, orders)))
end
Base.@constprop :aggressive function terms(a::Series, first::Real, last::Real)
    return terms(a, Val(Rational{Int}(first)), Val(Rational{Int}(last)))
end

# The power of `1/c` at a PN order, which is twice the order.
function power_of_order(order)
    half = Rational{Int}(order)
    denominator(half) ∈ (1, 2) && half ≥ 0 || throw(
        ArgumentError(
            "\nA PN order should be a non-negative multiple of 1/2.\n" *
            "Got $order.\n" *
            "See the docstring of `terms`.",
        ),
    )
    return 2numerator(half) ÷ denominator(half)
end
