# The product, the ratio, the reciprocal, and the reversion of the coefficients of series.

"""
    NoTerm()

Stand in for a zero term in a series.

The coefficients of a series are a tuple whose entry `k + 1` belongs to the power `k`.  A
power with zero coefficient will have `NoTerm()` in that slot, rather than zero, so the type
of the tuple records which terms are present.  Every operation on coefficients reads that
from the type when it is compiled, so a term that is not there compiles away.  Tuples don't
end with `NoTerm()`, so the length of a tuple is one more than the highest power actually
present.
"""
struct NoTerm end

Base.show(io::IO, ::NoTerm) = print(io, "NoTerm()")

# Each operation below is a generated function, whose code is written from the types of
# the tuples.  While that code is being written, a series is a list of entries: an entry
# is the expression of a coefficient, or `nothing` for a term that is not there.

# The entries of the tuple named `name`, whose type is `C`.
function entries(name::Symbol, C)
    return Any[fieldtype(C, i) === NoTerm ? nothing : :($name[$i]) for i ∈ 1:fieldcount(C)]
end

# The entry `i` of a list, where an entry past the end of the list is a term that is not
# there.
entry(list, i) = 1 ≤ i ≤ length(list) ? list[i] : nothing

# The expression of the tuple of some entries, without the absent ones at its end.
function coefficients_expression(list)
    last = findlast(!isnothing, list)
    last === nothing && return :(())
    return Expr(:tuple, (something(entry, :(NoTerm())) for entry ∈ list[1:last])...)
end

# The expression of the sum of some expressions, added from the left, or `nothing` for none.
sum_expression(terms) = isempty(terms) ? nothing : foldl((a, b) -> :($a + $b), terms)

# The entries of a series whose every coefficient is computed once and given a name, so
# that a later expression can use a coefficient several times.
function named!(statements, name::Symbol, list)
    return Any[
        if list[i] === nothing
            nothing
        else
            push!(statements, :($(Symbol(name, i)) = $(list[i])))
            Symbol(name, i)
        end for i ∈ eachindex(list)
    ]
end

"""
    series_map(f, a)

The coefficients `f(aₖ)` of the series whose coefficients are `a`, for a function that is
linear, such as a negation, a complex conjugation, or the product with one number.  A term
that is not there stays so.
"""
@generated function series_map(f, a::Tuple)
    return coefficients_expression(
        Any[aₖ === nothing ? nothing : :(f($aₖ)) for aₖ ∈ entries(:a, a)]
    )
end

"""
    series_shift(a, Val(k), Val(n))

The coefficients of the series whose coefficients are `a`, each moved up by `k` powers, as
by a factor whose power is `k`, and truncated to the first `n` powers.  For a negative `k`
the coefficients move down, and one that would move below the power 0 is an error.
"""
@generated function series_shift(a::Tuple, ::Val{k}, ::Val{n}) where {k,n}
    list = entries(:a, a)
    lost = findfirst(!isnothing, list[1:min(-k, end)])
    if lost !== nothing
        power = -k - lost + 1
        message =
            "\nA factor would move a term of a series to the power $power of c,\n" *
            "below the leading term of the series, which has the power 0.\n" *
            "See the docstring of `PNExpansion`."
        return :(throw(ArgumentError($message)))
    end
    return coefficients_expression(Any[entry(list, i - k) for i ∈ 1:n])
end

"""
    series_combination(operation, a, b)

The coefficients of the sum of two series, where `operation` is `+`, or of their difference,
where it is `-`.  The power `k` of the result is there if either series has it.
"""
@generated function series_combination(operation, a::Tuple, b::Tuple)
    a, b = entries(:a, a), entries(:b, b)
    return coefficients_expression(
        Any[
            if entry(b, i) === nothing
                entry(a, i)
            elseif entry(a, i) === nothing
                :(operation($(b[i])))
            else
                :(operation($(a[i]), $(b[i])))
            end for i ∈ 1:max(length(a), length(b))
        ]
    )
end

"""
    series_total(a, V)

The sum of the coefficients `a` as a value of the type `V`, which is the value of the series
at `1/c = 1`.  A series with no terms has the sum `zero(V)`.
"""
@generated function series_total(a::Tuple, ::Type{V}) where {V}
    total = sum_expression(filter(!isnothing, entries(:a, a)))
    return total === nothing ? :(zero(V)) : :(convert(V, $total))
end

"""
    series_selection(a, Val(powers))

The coefficients `a` with only the terms whose powers are among `powers`, a tuple or a
range of integers.
"""
@generated function series_selection(a::Tuple, ::Val{powers}) where {powers}
    list = entries(:a, a)
    return coefficients_expression(
        Any[(i - 1) ∈ powers ? list[i] : nothing for i ∈ eachindex(list)]
    )
end

# The entries of the first `n` coefficients of the product of two series,
# ``c_k = \sum_{i+j=k} a_i b_j``, where `product` is the expression of the function that
# multiplies two coefficients.
function product_entries(product, a, b, n)
    return Any[
        sum_expression(
            Any[
                :($product($(a[i]), $(b[k - i + 1]))) for i ∈ 1:min(k, length(a)) if
                a[i] !== nothing && entry(b, k - i + 1) !== nothing
            ],
        ) for k ∈ 1:n
    ]
end

"""
    series_product(product, a, b, Val(n))

The first `n` coefficients of the product of two series, ``c_k = \\sum_{i+j=k} a_i b_j``,
where `product` multiplies two coefficients.  It is `*`, or another product that is linear
in each factor, such as the dot product or the cross product of vectors.
"""
@generated function series_product(product, a::Tuple, b::Tuple, ::Val{n}) where {n}
    return coefficients_expression(
        product_entries(:product, entries(:a, a), entries(:b, b), n)
    )
end

# The entries of the first `n` coefficients of the ratio of two series, each of them a name
# whose computation is added to `statements`.  The quotient ``q`` of ``a`` by ``b``
# satisfies ``q_k = (a_k - \sum_{i=1}^{k} b_i q_{k-i}) / b_0``, so ``b_0`` has to be there.
function quotient_entries!(statements, a, b, n)
    push!(statements, :(scale = inv($(b[1]))))
    quotient = Any[]
    for k ∈ 1:n
        carried = sum_expression(
            Any[
                :($(b[i]) * $(quotient[k - i + 1])) for i ∈ 2:min(k, length(b)) if
                b[i] !== nothing && quotient[k - i + 1] !== nothing
            ],
        )
        aₖ = entry(a, k)
        remainder = if carried === nothing
            aₖ
        elseif aₖ === nothing
            :(-($carried))
        else
            :($aₖ - $carried)
        end
        push!(quotient, remainder === nothing ? nothing : Symbol(:q, k))
        remainder === nothing || push!(statements, :($(quotient[k]) = $remainder * scale))
    end
    return quotient
end

# What a ratio does where the series in its denominator has no term of the power 0.
function no_leading_term()
    message =
        "\nA series in a denominator should have a term of the power 0,\n" *
        "because only then is its reciprocal a series in 1/c.\n" *
        "See the docstring of `PNExpansion`."
    return :(throw(ArgumentError($message)))
end

"""
    series_ratio(a, b, Val(n))

The first `n` coefficients of the ratio of two series, which is the series ``q`` whose
product with `b` is `a`.  The denominator has to have a term of the power 0.  A coefficient
of `a` may be a vector, and one of `b` may not.
"""
@generated function series_ratio(a::Tuple, b::Tuple, ::Val{n}) where {n}
    a, b = entries(:a, a), entries(:b, b)
    entry(b, 1) === nothing && return no_leading_term()
    statements = Any[]
    quotient = quotient_entries!(statements, a, b, n)
    return Expr(:block, statements..., coefficients_expression(quotient))
end

"""
    series_reciprocal(b, Val(n))

The first `n` coefficients of the reciprocal of a series, which is the series whose product
with `b` is 1.  The series has to have a term of the power 0.
"""
@generated function series_reciprocal(b::Tuple, ::Val{n}) where {n}
    b = entries(:b, b)
    entry(b, 1) === nothing && return no_leading_term()
    statements = Any[]
    quotient = quotient_entries!(statements, Any[true], b, n)
    return Expr(:block, statements..., coefficients_expression(quotient))
end

"""
    series_reversion(a)

The coefficients of the reversion of a series, which is its inverse under composition: for
``f(x) = a_1 x + a_2 x^2 + ⋯ + a_n x^n``, the series ``g(y) = b_1 y + ⋯ + b_n y^n`` with
``g(f(x)) = x`` up to terms of the power ``n + 1``.

The series has no term of the power 0, so `a` begins with `NoTerm()`, and it has to have a
term of the power 1.  The result begins with `NoTerm()` as well.

The coefficients are given by Lagrange's formula, as [Johansson2011](@cite) states it:
where ``f(x) = x / h(x)``, the coefficient ``b_k`` is the coefficient of ``x^{k-1}`` in
``h(x)^k``, divided by ``k``.
"""
@generated function series_reversion(a::Tuple)
    a = entries(:a, a)
    if entry(a, 1) !== nothing || entry(a, 2) === nothing
        message =
            "\nA series that is reverted should have a term of the power 1\n" *
            "and none of the power 0, because only then is its inverse\n" *
            "under composition a series.\n" *
            "See the docstring of `series_reversion`."
        return :(throw(ArgumentError($message)))
    end
    n = length(a) - 1
    statements = Any[]
    h = quotient_entries!(statements, Any[true], a[2:end], n)
    hᵏ = h
    reversion = Any[nothing]
    for k ∈ 1:n
        push!(reversion, hᵏ[k] === nothing ? nothing : :($(hᵏ[k]) / $k))
        k < n &&
            (hᵏ = named!(statements, Symbol(:h, k + 1, :_), product_entries(:*, hᵏ, h, n)))
    end
    return Expr(:block, statements..., coefficients_expression(reversion))
end
