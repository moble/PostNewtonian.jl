@testsnippet SeriesFormulas begin
    # One expression that uses every operation on series: sums of terms, a product, a
    # whole power, and a ratio.  Its coefficients are integers and ratios of integers, so
    # it can be evaluated unchanged on rationals, floats, dual numbers, and symbolic
    # numbers.  `v` is a term of the power 1.
    function rational_function(v)
        return (1 + 2v + 3v^2) * (1 - v + v^3 / 4)^2 / (1 + v / 2 + v^2 / 3)
    end

    # The same on vectors: a series of vectors, dotted and crossed with itself, over a
    # series of numbers.
    function vector_function(v, n, λ)
        S = n + 2v * λ + v^2 * (n × λ)
        return (S ⋅ S) * (S × n) / (1 + v / 2)
    end

    # The PN orders at which the tests truncate a series: the lowest, a half-integer one,
    # the usual ones, and `1//0`, at which no term is dropped.
    const ORDERS = (0//1, 1//2, 1//1, 2//1, 7//2, 1//0)

    using LinearAlgebra: ⋅, ×
end

@testitem "A sum keeps the terms within its PN order and drops the rest" begin
    # A series that is truncated at the PN order `O` keeps the powers of `1/c` through
    # `2O`.  It is made by adding terms, and that is the one place where a term beyond
    # those powers is dropped.  This item adds the ten terms `v^0` to `v^9`, with `v` of
    # the power 1 and the coefficient 2, at each of seven PN orders.  At the PN order `O`
    # the series must have exactly the powers through `2O`, with the coefficients `2^k`,
    # and at `1//0`, at which no term is dropped, it must have all ten.  The numbers are
    # rationals, so the comparison is exact, and the tuple of coefficients is compared
    # with `===`, which compares its length.  A series that kept one term too many, or one
    # too few, would differ in length.
    using PostNewtonian: PNExpansion, PNTerm

    geometric(v) = 1 + v + v^2 + v^3 + v^4 + v^5 + v^6 + v^7 + v^8 + v^9

    for O ∈ (0//1, 1//2, 1//1, 3//2, 2//1, 7//2, 1//0)
        kept = isinf(O) ? 10 : Int(2O) + 1
        series = @inferred geometric(PNTerm{O,1}(2//1))
        @test series isa PNExpansion{O,Rational{Int}}
        @test series.coefficients === ntuple(k -> (2//1)^(k - 1), kept)
        @test sum(series) === (2//1)^kept - 1
    end

    # Where every term is beyond the PN order, the series has no terms, and its sum is the
    # zero of the type of its value.  That is why that type is in the type of the series.
    beyond = PNTerm{1//1,3}(2.5f0) + PNTerm{1//1,4}(1.5f0)
    @test beyond.coefficients === ()
    @test sum(beyond) === 0.0f0
end

@testitem "The arithmetic of series is that of truncated polynomials" setup = [
    DenseSeries, SeriesFormulas
] begin
    # The series arithmetic is checked against plain arithmetic on dense vectors of exact
    # rationals, at each of six PN orders.  Two series are built from terms, one with
    # every power and one with gaps, and each operation is compared with its definition:
    # the product with the convolution of the coefficients, cut at the PN order, and the
    # ratio, the reciprocal, and a negative power by multiplying back.  Every comparison is
    # exact, so any wrong coefficient fails, and so does a term dropped too early or kept
    # too long.  At the PN order `1//0` nothing is cut, and a ratio is carried to the
    # highest power of its operands, which the item after this one checks.
    using .DenseSeries: dense, product
    using PostNewtonian: PNExpansion, PNTerm

    for O ∈ ORDERS
        v = PNTerm{O,1}(1//2)
        a = 2 + 3v + 5v^2 + 7v^3 + 11v^4
        b = 13 - 17v^2 + 19v^5
        n = isinf(O) ? 12 : Int(2O) + 1
        A, B = dense(a.coefficients, n), dense(b.coefficients, n)
        same(series, expected) = dense(series.coefficients, n) == expected

        @test same(a + b, A + B)
        @test same(a - b, A - B)
        @test same(b - a, B - A)
        @test same(-a, -A)
        @test same(a + 1, A + dense((1,), n))
        @test same(1 - a, dense((1,), n) - A)
        @test same(3a, 3A)
        @test same(a * 3, 3A)
        @test same(a / 4, A / 4)
        @test same(a * b, product(A, B, n))
        @test same(b * a, product(A, B, n))
        @test same(a^2, product(A, A, n))
        @test same(a^3, product(product(A, A, n), A, n))
        @test same(a^1, A)
        @test same(a^0, dense((1,), n))

        # A term as a factor moves the powers, and one as a divisor moves them back.
        @test same(v^2 * a, [0; 0; A][1:n] / 4)
        @test same(a * v^2, [0; 0; A][1:n] / 4)
        @test same((v * a) / v, [A[1:(n - 1)]; isinf(O) ? A[n] : 0])

        # A ratio is checked by multiplying back, which is exact up to the PN order.
        if !isinf(O)
            @test same((a / b) * b, A)
            @test same(inv(b) * b, dense((1,), n))
            @test same(a^-2 * a^2, dense((1,), n))
            @test same((1 / b) * b, dense((1,), n))
            @test same((v / b) * b, dense(PNExpansion(v).coefficients, n))
        end
    end
end

@testitem "At the PN order `1//0`, a ratio stops at the highest power present" begin
    # A ratio of series has infinitely many terms, and at the PN order `1//0`, at which no
    # term is dropped, nothing says where to stop.  The rule is that it is carried to the
    # highest power that is present in its operands, so that a ratio of two series known
    # through 3PN is known through 3PN.  This item states that rule on small cases in exact
    # rationals: the coefficients must be the first few of the true quotient and no more.
    # The same ratios at a finite PN order are carried to that order whatever their
    # operands hold.
    using PostNewtonian: PNTerm

    v = PNTerm{1//0,1}(1//2)

    # 1 / (1 + v) = 1 - v + v² - ⋯, of which the operand has the powers 0 and 1.
    @test inv(1 + v).coefficients === (1//1, -1//2)
    # (1 + v³) / (1 + v) = 1 - v + v², which the operands carry through the power 3.
    @test ((1 + v^3) / (1 + v)).coefficients === (1//1, -1//2, 1//4, 0//1)
    # 1 / (1 - v²), where the series has no odd powers and neither has the quotient.
    @test (1 / (1 - v^2)).coefficients === (1//1, PostNewtonian.NoTerm(), 1//4)
    # v / (1 + v) = v - v² + ⋯, where the numerator is a term, and a series all the same.
    @test (v / (1 + v)).coefficients === (PostNewtonian.NoTerm(), 1//2)

    w = PNTerm{2//1,1}(1//2)
    @test inv(1 + w).coefficients === (1//1, -1//2, 1//4, -1//8, 1//16)
    @test ((1 + w^3) / (1 + w)).coefficients === (1//1, -1//2, 1//4, 0//1, 0//1)
end

@testitem "Operands of different PN orders give a series of the higher PN order" begin
    # A formula may bring together series that were truncated at different PN orders, as
    # when a quantity with a PN order of its own is used inside another.  The result takes
    # the higher of the two, so that no term of the longer series is lost.  The shorter
    # series is not extended: it contributes the terms that it has.
    using PostNewtonian: PNExpansion, PNTerm

    low = 1 + PNTerm{1//1,1}(2//1) + PNTerm{1//1,2}(3//1) + PNTerm{1//1,3}(4//1)
    high = 1 + PNTerm{2//1,1}(1//1) + PNTerm{2//1,4}(5//1)
    @test low.coefficients === (1//1, 2//1, 3//1)

    @test low + high isa PNExpansion{2//1}
    @test (low + high).coefficients === (2//1, 3//1, 3//1, PostNewtonian.NoTerm(), 5//1)
    @test (high - low).coefficients === (0//1, -1//1, -3//1, PostNewtonian.NoTerm(), 5//1)
    @test (low * high).coefficients === (1//1, 3//1, 5//1, 3//1, 5//1)
    @test low * PNTerm{2//1,1}(1//1) isa PNExpansion{2//1}
    @test low + PNTerm{1//0,7}(1//1) isa PNExpansion{1//0}
    @test (low + PNTerm{1 // 0,7}(1 // 1)).coefficients[8] === 1//1
end

@testitem "The terms of chosen PN orders can be taken from a series" begin
    # A paper may print a series to a higher PN order than the package takes from it, or
    # the package may take the low orders from one paper and the high ones from another.
    # `terms` keeps the terms of chosen PN orders, where a PN order is half a power of
    # `1/c`.  The series here has the coefficient `k` at the power `k`, so the kept powers
    # can be read from the result.  The comparisons are exact.  The selection must be known
    # when the code is compiled, which `@inferred` checks for orders written as literals.
    using PostNewtonian: NoTerm, PNTerm, terms

    N = NoTerm()
    series(v) = 10 + v + 2v^2 + 3v^3 + 4v^4 + 5v^5 + 6v^6 + 7v^7
    v = PNTerm{7//2,1}(1)
    s = series(v)

    @test terms(s, 1, 2).coefficients === (N, N, 2, 3, 4)
    @test terms(s, 0, 0).coefficients === (10,)
    @test terms(s, 3//2, 3//2).coefficients === (N, N, N, 3)
    @test terms(s, 1.5, 2.5).coefficients === (N, N, N, 3, 4, 5)
    @test terms(s, 3, 9).coefficients === (N, N, N, N, N, N, 6, 7)
    @test terms(s, 4, 5).coefficients === ()
    @test terms(s, (0, 3//2, 3)).coefficients === (10, N, N, 3, N, N, 6)
    @test terms(s, (5,)).coefficients === ()
    @test terms(v, 1//2, 1).coefficients === (N, 1)
    @test terms(v, (0, 1)).coefficients === ()

    between(v) = terms(series(v), 1, 5//2)
    chosen(v) = terms(series(v), (0, 3//2, 3))
    @test (@inferred between(v)).coefficients === (N, N, 2, 3, 4, 5)
    @test (@inferred chosen(v)).coefficients === (10, N, N, 3, N, N, 6)

    # A PN order is a multiple of one half that is not negative.
    @test_throws "multiple of 1/2" terms(s, 1//3, 2)
    @test_throws ArgumentError terms(s, 0, 0.3)
    @test_throws ArgumentError terms(s, (1, -1))
end

@testitem "A series of floats or complex numbers agrees with exact arithmetic" setup = [
    SeriesFormulas
] begin
    # The items above check the algebra in exact rationals.  This one checks that the same
    # code is sound in floating point: an expression with a product, a power, and a ratio
    # of series is evaluated on `Float32`, `Float64`, `BigFloat`, and complex numbers, and
    # compared with the same expression on the same number as an exact rational.
    #
    # The tolerance is 100 units of rounding times the sum of the sizes of the exact
    # coefficients.  The expression has about 60 multiplications and additions of
    # coefficients at the highest PN order, each of which rounds by at most half a unit of a
    # number no larger than that sum, so 30 units bound the error and 100 leaves a margin
    # of three.  A coefficient that was wrong, or evaluated in a narrower type, would be
    # off by 1e-8 at the least, against a tolerance of 1e-13 in `Float64`.
    using PostNewtonian: PNExpansion, PNTerm

    exact(x) = Rational{BigInt}(x)
    exact(z::Complex) = Complex(exact(real(z)), exact(imag(z)))

    for O ∈ ORDERS, x ∈ (0.3f0, 0.3, big"0.3", 0.3 + 0.2im, 0.3f0 - 0.2f0im)
        T = typeof(real(x))
        series = @inferred rational_function(PNTerm{O,1}(x))
        expected = rational_function(PNTerm{O,1}(exact(x)))
        @test series isa PNExpansion{O,typeof(x)}
        @test sum(series) isa typeof(x)
        @test length(series.coefficients) == length(expected.coefficients)
        size = sum(abs, expected.coefficients)
        @test abs(sum(series) - sum(expected)) ≤ 100 * eps(T) * size
        @test all(
            abs(series.coefficients[k] - expected.coefficients[k]) ≤ 100 * eps(T) * size for
            k ∈ eachindex(expected.coefficients)
        )
    end
end

@testitem "A series may have vectors for coefficients" setup = [SeriesFormulas] begin
    # The spins and the unit vectors of the orbit are vectors, so a series may have vectors
    # for coefficients, and series are dotted and crossed as vectors are.  This item
    # evaluates an expression with a sum of vector terms, a dot product, a cross product, a
    # scalar multiple, and a ratio by a series of numbers, on `Float64` vectors, and
    # compares it with the same expression on exact rational vectors.  The tolerance is the
    # 100 units of rounding of the item above, times the largest size of an exact
    # coefficient summed over the series.
    using PostNewtonian: PNExpansion, PNTerm
    using StaticArrays: SVector

    n = SVector(0.6, 0.0, 0.8)
    λ = SVector(0.0, 1.0, 0.0)
    exact(a) = Rational{BigInt}.(a)

    for O ∈ ORDERS
        series = @inferred vector_function(PNTerm{O,1}(0.3), n, λ)
        expected = vector_function(PNTerm{O,1}(Rational{BigInt}(0.3)), exact(n), exact(λ))
        @test series isa PNExpansion{O,SVector{3,Float64}}
        @test sum(series) isa SVector{3,Float64}
        size = sum(coefficient -> maximum(abs, coefficient), expected.coefficients)
        @test maximum(abs, sum(series) - sum(expected)) ≤ 100 * eps(Float64) * size
    end

    # A number added to a vector, or a vector in a denominator, is an error as it is for
    # plain vectors.
    v = PNTerm{2//1,1}(0.3)
    @test_throws MethodError (1 + v) + n
    @test_throws MethodError (1 + v) / (n + v * λ)
end

@testitem "The value of a series has the same type at every PN order" setup = [
    SeriesFormulas, Allocations
] begin
    # A term that is dropped must not take its type with it.  The modes of the waveform
    # have their first imaginary terms at 2.5PN, and a vector such as a precession rate has
    # its first term above the lowest PN order, so without this rule a mode would be real
    # at low orders and complex at high ones, and a vector would be the number zero where
    # it has no term.  Code that is written for one PN order would then fail at another.
    #
    # Each formula below has a term whose type differs from that of its leading term: a
    # complex term, a vector, a dual number, or a `BigFloat`.  Each is evaluated at six PN
    # orders, of which the lowest drop that term.  The type of the sum must be the same at
    # every one, and it is compared with `===`, so any dependence on the PN order fails.
    # The formulas cover the sum of terms, the three products, the ratio, the reciprocal,
    # a power, and a number or a vector beside a series.  Where no term is left, the sum
    # must be the zero of that type, which is compared exactly.
    using PostNewtonian: PNExpansion, PNTerm
    using ForwardDiff: Dual
    using StaticArrays: SVector

    # These are constants so that the formulas below, which name them, can be inferred.
    const n = SVector(0.6, 0.0, 0.8)
    const λ = SVector(0.0, 1.0, 0.0)
    const ẑ = SVector(0, 0, 1)
    const d = Dual(0.3, 1.0)
    D = typeof(d)
    V = SVector{3,Float64}

    formulas = (
        (v -> 1 + v + im * v^5, ComplexF64),
        (v -> (1 + v) * (1 + im * v^5), ComplexF64),
        (v -> (1 + v) / (1 + im * v^5), ComplexF64),
        (v -> inv(1 + im * v^5), ComplexF64),
        (v -> (1 + v + im * v^5)^2, ComplexF64),
        (v -> im * v^5 * (1 + v), ComplexF64),
        (v -> (2 + 3im) * (v + v^2), ComplexF64),
        (v -> (v + v^2) / (2 + 3im), ComplexF64),
        (v -> v * n + v^2 * (n × λ), V),
        (v -> (v + v^2) * n, V),
        (v -> (v * n) × (λ + v * n), V),
        (v -> (v * n) / (1 + v), V),
        (v -> ẑ + v * n, V),
        (v -> ẑ × (v * n + v^2 * λ), V),
        (v -> (v * n) ⋅ (v * λ + v^2 * n), Float64),
        (v -> ẑ ⋅ (v * n + v^2 * λ), Float64),
        (v -> 1 + v + d * v^5, D),
        (v -> (1 + v) * (1 + d * v^5), D),
        (v -> 1 + v + big"0.5" * v^5, BigFloat),
    )

    for (formula, type) ∈ formulas, O ∈ ORDERS
        v = PNTerm{O,1}(0.3)
        series = @inferred formula(v)
        @test series isa PNExpansion{O,type}
        @test typeof(@inferred sum(series)) === type
        type === BigFloat || @test allocations(sum ∘ formula, v) == 0
    end

    # At the lowest PN order each of these has no term left, and its sum is the zero of its
    # type: a vector for a vector, and a complex zero for a complex series.
    v = PNTerm{0//1,1}(0.3)
    @test sum(v * n + v^2 * (n × λ)) === SVector(0.0, 0.0, 0.0)
    @test sum((v * n) × (λ + v * n)) === SVector(0.0, 0.0, 0.0)
    @test sum((v * n) ⋅ (v * λ + v^2 * n)) === 0.0
    @test sum(im * v^5 * (1 + v)) === 0.0 + 0.0im
    @test sum(d * v^5 * (1 + v)) === zero(D)

    # Where a term is left, the sum is that term in the type of the whole series.
    @test sum(1 + v + im * v^5) === 1.0 + 0.0im
    @test sum(ẑ + v * n) === SVector(0.0, 0.0, 1.0)
    @test sum(1 + v + d * v^5) === Dual(1.0, 0.0)

    # A series in a `Float32` keeps that type through whole numbers and `im`.
    w = PNTerm{0//1,1}(0.3f0)
    @test sum(1 + w + im * w^5) === 1.0f0 + 0.0f0im
    @test sum(2 * (w + w^2)) === 0.0f0
end

@testitem "A dual number passes through a series with its derivative" setup = [
    SeriesFormulas
] begin
    # A derivative is taken by evaluating a quantity on dual numbers, so the arithmetic of
    # series has to carry them: a bare `1` beside a dual number must become a dual number,
    # and each coefficient must end with the derivative of that coefficient.  This item
    # evaluates the expression of the items above on a dual number.  The values must equal
    # the `Float64` coefficients bit for bit, because the same operations are done on them.
    # The derivative of each coefficient is compared with that of the exact coefficient,
    # which is a rational function of `x`: its difference quotient in exact rationals with
    # a step of 2^-100 is wrong by 1e-57 at most.  The tolerance is 800 units of rounding
    # times the sum of the sizes of the coefficients over `x`, which is the 100 of the item
    # above times the highest power, 8, by which a derivative can multiply a rounding error.
    using PostNewtonian: PNExpansion, PNTerm
    using ForwardDiff: Dual, partials, value

    x = 0.3
    h = 1//big(2)^100
    at(x, O) = rational_function(PNTerm{O,1}(x)).coefficients

    for O ∈ ORDERS
        series = @inferred rational_function(PNTerm{O,1}(Dual(x, 1.0)))
        @test series isa PNExpansion{O,Dual{Nothing,Float64,1}}
        @test all(coefficient isa Dual for coefficient ∈ series.coefficients)
        @test map(value, series.coefficients) === at(x, O)

        center, above, below = (at(Rational{BigInt}(x) + δ, O) for δ ∈ (0, h, -h))
        size = sum(abs, center) / x
        for k ∈ eachindex(center)
            slope = (above[k] - below[k]) / 2h
            error = abs(partials(series.coefficients[k], 1) - slope)
            @test error ≤ 800 * eps(Float64) * size
        end
    end
end

@testitem "A symbolic number passes through a series, and no float enters" setup = [
    SeriesFormulas, SymbolicNumbers
] begin
    # Generated code is made by evaluating the formulas on symbolic numbers, which have no
    # value to branch on and no float type to promote to.  So the arithmetic of series must
    # not branch on a value, and must not bring in a float of its own.  The symbolic number
    # of the tests refuses to be combined with a float, so the evaluation succeeds only if
    # none appears.  The expression that it records is then carried out on a `BigFloat`
    # and on a `Float64`, and each coefficient must equal the direct evaluation exactly,
    # because the record is the same operations in the same order.
    using .SymbolicNumbers: Symbolic, value
    using PostNewtonian: PNExpansion, PNTerm

    for O ∈ ORDERS
        series = rational_function(PNTerm{O,1}(Symbolic(:x)))
        @test series isa PNExpansion{O,Symbolic}
        for x ∈ (0.3, big"0.3")
            direct = rational_function(PNTerm{O,1}(x))
            @test length(series.coefficients) == length(direct.coefficients)
            @test all(
                value(series.coefficients[k], typeof(x), (x=x,)) == direct.coefficients[k]
                for k ∈ eachindex(direct.coefficients)
            )
        end
    end

    # A float that meets a symbolic coefficient is refused.
    @test_throws ErrorException 1.5 + (1 + PNTerm{2//1,1}(Symbolic(:x)))
end

@testitem "A series as long as a real formula is compiled to plain arithmetic" setup = [
    Allocations
] begin
    # The flux of a binary at 3.5PN is a series of eight powers with logarithms and
    # irrational constants, multiplied and divided by other such series.  The evolution
    # evaluates expressions of that size at every step, so they must compile to plain
    # arithmetic: the type of the result must be inferred, and nothing may be allocated.
    # This item builds a formula of that shape in the exact arithmetic of `PNBase`, with
    # half-integer powers written as papers write them, and checks both at four PN orders.
    # Its numbers are typical of such a formula, and nothing depends on their being those
    # of any paper.  It also checks the value at 3.5PN against the same polynomial written
    # out in `BigFloat`, within 100 units of rounding times the sum of the sizes of the
    # terms, as in the items above.
    using PostNewtonian: PNExpansion, PNTerm, γₑ

    baremodule Shape
    using Base: π
    using PostNewtonian: γₑ, ζ
    using PostNewtonian.PNBase

    flux(x, ν) =
        1 +
        (-1247 / 336 - 35 / 12 * ν) * x +
        4π * x^(3 / 2) +
        (-44711 / 9072 + 9271 / 504 * ν + 65 / 18 * ν^2) * x^2 +
        (-8191 / 672 - 583 / 24 * ν) * π * x^(5 / 2) +
        (6643739519 / 69854400 + 16 / 3 * π^2 - 1712 / 105 * γₑ - 856 / 105 * ln(16 * x)) *
        x^3 +
        (-16285 / 504 + 214745 / 1728 * ν) * π * x^(7 / 2) +
        ζ(3) * x^4

    energy(x, ν) = 1 + (-3 / 4 - ν / 12) * x + (-27 / 8 + 19 / 8 * ν - ν^2 / 24) * x^2
    ratio(x, ν) = flux(x, ν) / (energy(x, ν) * (1 + 3 / 2 * x)^2)
    end

    ν = 0.2
    for O ∈ (2//1, 7//2, 4//1, 1//0)
        x = PNTerm{O,2}(0.1)
        for formula ∈ (Shape.flux, Shape.ratio)
            @test (@inferred formula(x, ν)) isa PNExpansion{O,Float64}
            @test allocations(formula, x, ν) == 0
        end
    end

    b = big(0.1)
    ξ = sqrt(b)
    β = big(ν)
    terms = (
        big(1),
        (-big(1247) / 336 - big(35) / 12 * β) * b,
        4 * big(π) * ξ^3,
        (-big(44711) / 9072 + big(9271) / 504 * β + big(65) / 18 * β^2) * b^2,
        (-big(8191) / 672 - big(583) / 24 * β) * big(π) * ξ^5,
        (
            big(6643739519) / 69854400 + big(16) / 3 * big(π)^2 -
            big(1712) / 105 * big(γₑ) - big(856) / 105 * log(16 * b)
        ) * b^3,
        (-big(16285) / 504 + big(214745) / 1728 * β) * big(π) * ξ^7,
    )
    series = Shape.flux(PNTerm{7//2,2}(0.1), ν)
    @test length(series.coefficients) == 8
    @test abs(sum(series) - sum(terms)) ≤ 100 * eps(Float64) * sum(abs, terms)
end

@testitem "A logarithm of the expansion variable is part of its term's coefficient" begin
    # A paper prints a term such as `x^3 ln(16x)` and counts it by its power of `x` alone.
    # The logarithm of a `PNTerm` is therefore an ordinary number, the logarithm of its
    # value, and it becomes part of a coefficient.  This item checks that on two series,
    # each with a logarithm at 3PN.  Their coefficients are compared exactly with the same
    # arithmetic on plain numbers.  Those of their product and their ratio are compared
    # with coefficients worked out by hand, within 8 units of rounding, where a logarithm
    # counted at another power would change a coefficient by more than a tenth of itself.
    # Below 3PN the term with the logarithm must be dropped and leave a finite sum.  The
    # logarithm of a term beyond its PN order must be finite, which it is not in the
    # package before the rewrite.  On a dual number, the derivative of the sum must
    # include that of the logarithm.
    using PostNewtonian: PNExpansion, PNTerm, NoTerm
    using ForwardDiff: Dual, partials, value

    flux(x) = 1 + 2x + (3 + 4 * log(16 * x)) * x^3
    energy(x) = 1 - x / 2 + (1 / 3 - log(x) / 5) * x^3

    ξ = 0.1
    A, B = 3 + 4 * log(16 * ξ), 1 / 3 - log(ξ) / 5
    N = NoTerm()
    ϵ = 8eps()

    # The logarithm of a term is that of its value, whatever its PN order and its power.
    for O ∈ (0//1, 1//1, 3//1, 1//0)
        x = PNTerm{O,2}(ξ)
        @test log(x) === log(ξ)
        @test log(16 * x^3) === log(16 * ξ^3)
    end

    # From 3PN on, each logarithm is in the coefficient of the power 6 of `1/c`.
    for O ∈ (3//1, 7//2, 1//0)
        x = PNTerm{O,2}(ξ)
        @test (@inferred flux(x)).coefficients === (1.0, N, 2ξ, N, N, N, A * ξ^3)
        @test (@inferred energy(x)).coefficients === (1.0, N, -ξ / 2, N, N, N, B * ξ^3)
    end

    # (1 + 2x + A x³)(1 - x/2 + B x³) = 1 + 3x/2 - x² + (A + B) x³ + ⋯, and
    # (1 + 2x + A x³) / (1 - x/2 + B x³) = 1 + 5x/2 + 5x²/4 + (A - B + 5/8) x³ + ⋯.
    x = PNTerm{3//1,2}(ξ)
    product = (flux(x) * energy(x)).coefficients
    ratio = (flux(x) / energy(x)).coefficients
    @test product[[2, 4, 6]] === (N, N, N)
    @test ratio[[2, 4, 6]] === (N, N, N)
    @test all(isapprox.(product[[1, 3, 5, 7]], (1, 3ξ / 2, -ξ^2, (A + B) * ξ^3); rtol=ϵ))
    @test all(
        isapprox.(ratio[[1, 3, 5, 7]], (1, 5ξ / 2, 5ξ^2 / 4, (A - B + 5 / 8) * ξ^3); rtol=ϵ)
    )

    # Below 3PN the term is dropped, and what is left has a finite sum.
    @test flux(PNTerm{2//1,2}(ξ)).coefficients === (1.0, N, 2ξ)
    @test sum(flux(PNTerm{2//1,2}(ξ))) === 1.0 + 2ξ
    @test sum(energy(PNTerm{0//1,2}(ξ))) === 1.0

    # d/dx of `flux` is 2 + 3A x² + 4x².  The 2 is from its term 2x, and the 4x² is from
    # the derivative of the logarithm, so below 3PN the derivative is the 2 alone.
    kept = sum(flux(PNTerm{3//1,2}(Dual(ξ, 1.0))))
    @test value(kept) === sum(flux(x))
    @test partials(kept, 1) ≈ 2 + 3A * ξ^2 + 4ξ^2 rtol = ϵ
    @test partials(sum(flux(PNTerm{2//1,2}(Dual(ξ, 1.0)))), 1) === 2.0
end

@testitem "Anything not a series in 1/c is an error" begin
    # A series starts at its leading term, which has the power 0, and has whole powers of
    # `1/c` after it.  A term with a power of `c` cannot be added to one, and a factor that
    # would move a term of a series to a power of `c` cannot be applied.  A series in a
    # denominator needs a term of the power 0, or the quotient would begin with a power of
    # `c`.  Each of these is an error that says what was wrong, because the alternative is
    # a series whose terms are silently in the wrong places.  The type refuses coefficients
    # that end with `NoTerm()` or that reach beyond the PN order, which no operation makes.
    using PostNewtonian: NoTerm, PNExpansion, PNTerm

    O = 2//1
    v, c = PNTerm{O,1}(0.3), PNTerm{O,-1}(1.0)
    s = 1 + v + v^2

    @test_throws "power 1 of c cannot be added" 1 + c
    @test_throws "power 2 of c cannot be added" s + c^2
    @test_throws "to the power 1 of c" s / v
    @test_throws "to the power 2 of c" s * c^2
    @test_throws "term of the power 0" s / (v + v^2)
    @test_throws "term of the power 0" inv(v + v^2)
    @test_throws "term of the power 0" 1 / (v * s)

    # A factor of `c` is fine where the series has no term that it would move too far.
    @test (c * (v + v^2)).coefficients === (0.3, 0.3^2)

    @test_throws "do not end with `NoTerm()`" PNExpansion{O,Float64}((1.0, NoTerm()))
    @test_throws "does not have the power 5" PNExpansion{O,Float64}((1.0, 2, 3, 4, 5, 6))
    @test_throws ArgumentError PNExpansion{2,Float64}((1.0,))
    @test_throws ArgumentError PNExpansion{O,1.0}((1.0,))
end
