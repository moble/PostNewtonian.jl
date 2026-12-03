@testmodule DenseSeries begin
    # Series arithmetic done the plain way, for the tests to compare with.  A series is a
    # vector of exact rationals in which entry `k + 1` is the coefficient of the power `k`,
    # and a term that is absent is a zero.  Nothing here reads a type, and each function is
    # the definition of its operation, so it shares no step with the package's kernels.
    using PostNewtonian: NoTerm

    const Exact = Rational{BigInt}

    # The dense form of a tuple of coefficients, padded or cut to `n` entries.
    function dense(coefficients::Tuple, n=length(coefficients))
        return Exact[
            k ≤ length(coefficients) && !(coefficients[k] isa NoTerm) ? coefficients[k] : 0
            for k ∈ 1:n
        ]
    end

    # Every way for a series to have or lack each of its first `n` powers, as tuples of
    # coefficients.  Entry `k` is `values[k]` or `NoTerm()`, no tuple ends with `NoTerm()`,
    # and the empty tuple is the series with no terms.
    function patterns(values)
        found = Any[()]
        for mask ∈ 1:(2 ^ length(values) - 1)
            last = 8 * sizeof(mask) - leading_zeros(mask)
            push!(found, ntuple(k -> isodd(mask >> (k - 1)) ? values[k] : NoTerm(), last))
        end
        return found
    end

    # The product of two dense series, to `n` entries: the coefficient of the power `k` is
    # the sum of `a[i] * b[j]` over the powers with `i + j = k`.
    function product(a, b, n)
        c = zeros(Exact, n)
        for i ∈ eachindex(a), j ∈ eachindex(b)
            i + j - 1 ≤ n && (c[i + j - 1] += a[i] * b[j])
        end
        return c
    end

    # The composition `g(f(x))` of two dense series, to `n` entries, by Horner's rule.
    function composition(g, f, n)
        result = zeros(Exact, n)
        for coefficient ∈ reverse(g)
            result = product(result, f, n)
            result[1] += coefficient
        end
        return result
    end
end

@testsnippet Allocations begin
    # The bytes that a call allocates once it is compiled.  The call is made inside a
    # function, where the types of its arguments are known, because a call from the top
    # level of a test item allocates for its dynamic dispatch alone.
    function allocations(f::F, arguments::Vararg{Any,N}) where {F,N}
        f(arguments...)
        return @allocated f(arguments...)
    end
end

@testitem "The operations on coefficients are those of truncated polynomials" setup = [
    DenseSeries
] begin
    # The coefficients of a series are a tuple in which an absent term is `NoTerm()`, and
    # each operation is generated from the types of its tuples.  So the code that runs is
    # different for every pattern of present and absent terms, and each pattern has to be
    # tested.  This item takes every pattern through the power 3 for one operand, and
    # every pattern through the power 2 for the other, with coefficients that are distinct
    # primes, so that no two terms cancel by accident.
    #
    # The arithmetic is in exact rationals, and every comparison is exact.  The sum, the
    # difference, the product, the shift, the selection, and the total are compared with
    # their definitions on dense vectors, in which an absent term is a zero.  A ratio is
    # checked by its defining property: its product with the denominator gives back the
    # numerator, to as many terms as were asked for.  Any wrong coefficient fails, and so
    # does a term that was dropped where it should have been kept, because the dense
    # vector has it.  Every result is also checked not to end with `NoTerm()`.
    using .DenseSeries: dense, patterns, product
    using PostNewtonian:
        NoTerm,
        series_combination,
        series_map,
        series_product,
        series_ratio,
        series_reciprocal,
        series_selection,
        series_shift,
        series_total

    trimmed(result) = isempty(result) || !(result[end] isa NoTerm)
    n = 6

    for a ∈ patterns((2//1, 3//1, 5//1, 7//1)), b ∈ patterns((11//1, 13//1, 17//1))
        A, B = dense(a, n), dense(b, n)

        added = series_combination(+, a, b)
        subtracted = series_combination(-, a, b)
        multiplied = series_product(*, a, b, Val(n))
        @test dense(added, n) == A + B
        @test dense(subtracted, n) == A - B
        @test dense(multiplied, n) == product(A, B, n)
        @test trimmed(added) && trimmed(subtracted) && trimmed(multiplied)

        # A product cut short has the same first coefficients.
        @test dense(series_product(*, a, b, Val(2)), 2) == product(A, B, 2)

        if !isempty(b) && !(b[1] isa NoTerm)
            ratio = series_ratio(a, b, Val(n))
            reciprocal = series_reciprocal(b, Val(n))
            @test product(dense(ratio, n), B, n) == A
            @test product(dense(reciprocal, n), B, n) == dense((1//1,), n)
            @test trimmed(ratio) && trimmed(reciprocal)
        else
            @test_throws "term of the power 0" series_ratio(a, b, Val(n))
            @test_throws "term of the power 0" series_reciprocal(b, Val(n))
        end
    end

    for a ∈ patterns((2//1, 3//1, 5//1, 7//1))
        A = dense(a, n)
        @test dense(series_map(-, a), n) == -A
        @test series_total(a, Rational{Int}) == sum(A)
        @test series_total(a, Rational{Int}) isa Rational{Int}

        # The total has the type that is asked for, whichever terms are present.
        @test series_total(a, Complex{Rational{Int}}) ===
            Complex(series_total(a, Rational{Int}), 0//1)

        # Moving up by two powers, and keeping the powers 0 and 2 or the powers 1 to 3.
        @test dense(series_shift(a, Val(2), Val(n)), n) == [0; 0; A[1:(n - 2)]]
        @test dense(series_shift(a, Val(2), Val(3)), 3) == [0, 0, A[1]]
        @test dense(series_selection(a, Val((0, 2))), n) == [A[1], 0, A[3], 0, 0, 0]
        @test dense(series_selection(a, Val(1:3)), n) == [0, A[2], A[3], A[4], 0, 0]
        @test trimmed(series_shift(a, Val(2), Val(n)))
        @test trimmed(series_selection(a, Val((0, 2))))

        # Moving down by one power is possible only for a series with no term of the
        # power 0, which would otherwise be moved to a power of `c`.
        if isempty(a) || a[1] isa NoTerm
            @test dense(series_shift(a, Val(-1), Val(n)), n) == [A[2:n]; 0]
        else
            @test_throws "to the power 1 of c" series_shift(a, Val(-1), Val(n))
        end
    end
end

@testitem "A term that is absent stays absent, and costs nothing" setup = [Allocations] begin
    # The reason for `NoTerm()` is that a series such as the binding energy of a binary
    # without spins has no terms of odd power, and no arithmetic should be done on them.
    # The type of a result has to show which terms are present, so that the next operation
    # can skip the absent ones as well.  The product of two series with only even powers
    # must have only even powers, and its ratio and reciprocal too.  The types are compared
    # exactly.  Each call must also have a type that the compiler can infer, and must
    # allocate nothing, which is what "costs nothing" means when the code runs.
    using PostNewtonian:
        NoTerm, series_combination, series_product, series_ratio, series_reciprocal

    N = NoTerm
    even = (1.5, NoTerm(), 2.5, NoTerm(), 3.5)
    odd = (NoTerm(), 0.5, NoTerm(), 0.25)

    @test (@inferred series_product(*, even, even, Val(7))) isa
        Tuple{Float64,N,Float64,N,Float64,N,Float64}
    @test (@inferred series_product(*, even, odd, Val(7))) isa
        Tuple{N,Float64,N,Float64,N,Float64}
    @test (@inferred series_ratio(odd, even, Val(6))) isa
        Tuple{N,Float64,N,Float64,N,Float64}
    @test (@inferred series_reciprocal(even, Val(6))) isa Tuple{Float64,N,Float64,N,Float64}
    @test (@inferred series_combination(+, even, odd)) isa NTuple{5,Float64}
    @test (@inferred series_combination(-, odd, odd)) isa Tuple{N,Float64,N,Float64}

    # The product of series with no power in common is the series with no terms.
    @test series_product(*, (NoTerm(), 1.0), (NoTerm(), 2.0), Val(2)) === ()

    @test allocations(series_product, *, even, odd, Val(7)) == 0
    @test allocations(series_ratio, odd, even, Val(6)) == 0
    @test allocations(series_reciprocal, even, Val(6)) == 0
end

@testitem "The product takes the function that multiplies two coefficients" begin
    # A spin is a vector with a power of `1/c`, so a series may have vectors for
    # coefficients, and the product of two such series is their dot product or their cross
    # product.  One kernel serves all three, by taking the function that multiplies two
    # coefficients.  The order of the factors must be kept, because the cross product
    # changes its sign with it.  The coefficients here are small integers, so the
    # comparisons are exact.
    using PostNewtonian: NoTerm, series_product, series_ratio
    using LinearAlgebra: ⋅, ×
    using StaticArrays: SVector

    x, y, z = SVector(1, 0, 0), SVector(0, 1, 0), SVector(0, 0, 1)
    a = (x, 2y, NoTerm(), 3z)
    b = (y, NoTerm(), x + z)

    @test series_product(⋅, a, b, Val(4)) === (0, 2, 1, 0)
    @test series_product(×, a, b, Val(4)) === (z, 0 * x, -y, -x - 2z)
    @test series_product(×, b, a, Val(4)) === (-z, 0 * x, y, x + 2z)
    @test series_product(*, (2, 3), a, Val(3)) === (2x, 4y + 3x, 6y)

    # A series of vectors may be divided by a series of numbers.
    @test series_ratio((2.0x, 4.0y), (2.0, 1.0), Val(2)) === (1.0x, 2.0y - 0.5x)
end

@testitem "The reversion of a series undoes the series" setup = [DenseSeries] begin
    # The reversion of `f(x) = a₁ x + a₂ x² + ⋯` is the series `g` with `g(f(x)) = x`.  It
    # is tested by that property and against closed forms.  The property is checked in
    # exact rationals for every pattern of present and absent terms through the power 5,
    # in both orders of composition: through the highest power of the series, the
    # composition has to be exactly `x`.  Two reversions are known in closed form.  The series of the sine reverts to
    # that of the arcsine, and `x eˣ` reverts to Lambert's function, whose coefficient of
    # `xⁿ` is `(-n)ⁿ⁻¹ / n!`.  Both are compared exactly.  The sine also shows that a series
    # with odd powers only has a reversion with odd powers only, in its type.
    using .DenseSeries: composition, dense, patterns
    using PostNewtonian: NoTerm, series_reversion

    for tail ∈ patterns((3//1, 5//1, 7//1, 11//1))
        f = (NoTerm(), 2//1, tail...)
        g = @inferred series_reversion(f)
        n = length(f)
        @test g[1] isa NoTerm && !(g[end] isa NoTerm)
        @test length(g) ≤ n
        @test composition(dense(g, n), dense(f, n), n) == dense((NoTerm(), 1//1), n)
        @test composition(dense(f, n), dense(g, n), n) == dense((NoTerm(), 1//1), n)
    end

    sine = (NoTerm(), 1//1, NoTerm(), -1//6, NoTerm(), 1//120, NoTerm(), -1//5040)
    arcsine = (NoTerm(), 1//1, NoTerm(), 1//6, NoTerm(), 3//40, NoTerm(), 15//336)
    @test series_reversion(sine) === arcsine
    @test series_reversion(arcsine) === sine

    x_exp = (NoTerm(), ntuple(k -> 1//factorial(k - 1), 7)...)
    lambert = (NoTerm(), ntuple(k -> (-k)^(k - 1)//factorial(k), 7)...)
    @test series_reversion(x_exp) === lambert

    # A series with a term of the power 0, or without one of the power 1, has no reversion
    # that is a series.
    @test_throws ArgumentError series_reversion((1.0, 2.0))
    @test_throws ArgumentError series_reversion((NoTerm(), NoTerm(), 2.0))
    @test_throws "term of the power 1" series_reversion(())
end
