@testmodule ExactFormulas begin
    # Formulas typed as a formula module types them: in a bare module, where the
    # arithmetic is that of `PNBase` and not that of `Base`.  Each one is a function, so
    # that the tests can look at the code that the compiler makes of it.
    using PostNewtonian: PostNewtonian

    baremodule Formulas
    using Base: π, im
    using PostNewtonian: γₑ, ζ
    using PostNewtonian.PNBase

    # Numbers whose arithmetic is exact already.
    ratio() = 35 / 12
    mixed() = (1 + 2) * 3 - 4 / 6
    whole() = 1 + 2 * 3 - 4
    power() = 2^10
    reciprocal_power() = (2 / 3)^-3
    complex_ratio() = (2 + 3im) / 4
    conjugate() = conj(2 + 3im)

    # Numbers that are exact but have no exact machine representation.
    four_pi() = 4π
    log_two() = ln(2)
    root() = √(15 / 14)
    zeta_two() = π^2 / 6
    half_power() = 2^(3 / 2)
    exponential() = exp(1)

    # A sum in which each kind of exact number meets `x` once.
    constants(x) =
        35 / 12 * x +
        4π * x +
        ln(2) * x +
        √(15 / 14) * x +
        π^2 / 6 * x +
        2^(3 / 2) * x +
        γₑ * x - ζ(3) * x

    # A polynomial with the same constants, as a formula has them.
    polynomial(x) =
        35 / 12 * x + 4π * x^2 - ln(2) * x^3 +
        √(15 / 14) * x^4 +
        π^2 / 6 * x^5 +
        2^(3 / 2) * x^6 +
        γₑ * x^7 - ζ(3) * x^8

    tenths(x) = 1 / 10 + 2 / 10 + x
    complex_coefficient(x) = (2 + 3im) / 4 * x - 16π * im * x^2
    half_powers(x) = x^(3 / 2) + 2 * x^(5 / 2) - x^(1 / 3) + x^(4 / 2)

    # A constant vector of whole numbers, alone and where it meets `x`.
    third_of_a_vector() = 1 / 3 * [1, 0, 2]
    scaled_vector(x) = 1 / 3 * [1, 0, 2] * x
    turned_vector(x) = π * [1, 0, 2] * x

    # Arithmetic that overflows a machine integer.
    sum_too_large() = 9223372036854775807 + 1
    difference_too_large() = -9223372036854775807 - 2
    product_too_large() = 3037000500 * 3037000500
    negation_too_large() = -(-9223372036854775807 - 1)
    power_too_large() = 2^64
    denominator_too_large() = (1 / 3)^41
    complex_too_large() = (3037000500 + im) * (3037000500 - im)
    factorial_too_large() = factorial(21)
    double_factorial(n) = doublefactorial(n)

    # Coefficients that overflow a machine integer, where they meet `x`.
    factorial_ratio(x) = factorial(25) / factorial(23) * x
    beyond_floats(x) = factorial(171) * x
    end

    # The terms of `Formulas.polynomial` in Julia's own arithmetic.
    function reference_terms(x)
        ζ₃ = big(PostNewtonian.ζ(3))
        γ = big(PostNewtonian.γₑ)
        return (
            big(35) / 12 * x,
            4 * big(π) * x^2,
            -log(big(2)) * x^3,
            sqrt(big(15) / 14) * x^4,
            big(π)^2 / 6 * x^5,
            sqrt(big(8)) * x^6,
            γ * x^7,
            -ζ₃ * x^8,
        )
    end

    # The value of `Formulas.polynomial`, and the sum of the sizes of its terms, to which
    # the rounding of a sum is proportional.  Both are computed at four times the precision
    # in force, so their own rounding is far below what the tests measure.
    function reference(x)
        return setprecision(BigFloat, 4 * precision(BigFloat)) do
            terms = reference_terms(big(x))
            return sum(terms), sum(abs, terms)
        end
    end
end

@testitem "The numbers of a formula stay exact" setup = [ExactFormulas] begin
    # A coefficient such as `35 / 12` is typed as its paper prints it, and it has to reach
    # the binary's numbers without having been rounded on the way, because a `Float64`
    # that was rounded once cannot serve a `BigFloat` afterwards.  This item evaluates
    # formulas that contain no inexact number.  Where the arithmetic is exact, the result
    # is an integer or a rational and is compared with `===`.  Where it is not, as for
    # `4π`, the result must be an `Exact` number, which records the operation, and its
    # value in `BigFloat` is compared with `==` against the same operations in Julia's own
    # arithmetic.  Any rounding before the number type is known would fail one of these.
    using .ExactFormulas: Formulas
    using PostNewtonian: PNBase

    @test Formulas.ratio() === 35//12
    @test Formulas.mixed() === 25//3
    @test Formulas.whole() === 3
    @test Formulas.power() === 1024//1
    @test Formulas.reciprocal_power() === 27//8
    @test Formulas.complex_ratio() === (1//2) + (3//4)im
    @test Formulas.conjugate() === (2//1) - (3//1)im
    @test Formulas.double_factorial(7) === 105
    @test Formulas.double_factorial(8) === 384
    @test Formulas.double_factorial(0) === Formulas.double_factorial(-1) === 1
    @test Formulas.third_of_a_vector() == [1//3, 0//1, 2//3]
    @test Formulas.third_of_a_vector() isa Vector{Rational{Int}}

    for (formula, value) ∈ (
        Formulas.four_pi => 4 * big(π),
        Formulas.log_two => log(big(2)),
        Formulas.root => sqrt(big(15) / big(14)),
        Formulas.zeta_two => big(π)^2 / 6,
        Formulas.half_power => sqrt(big(2))^3,
        Formulas.exponential => exp(big(1)),
    )
        @test formula() isa PNBase.Exact
        @test PNBase.inexact(BigFloat, formula()) == value
    end

    # An inexact number is not touched, and an exact one prints as what it is.
    @test PNBase.inexact(BigFloat, 1.5f0) === 1.5f0
    @test repr(Formulas.four_pi()) == "*(4, π)"
    @test repr(Formulas.zeta_two()) == "/(^(π, 2), 6)"

    # Exactness lasts until the inexact number arrives: one tenth and two tenths make three
    # tenths, where `Float64` arithmetic would have made 0.30000000000000004.
    @test Formulas.tenths(0.0) === 3 / 10
    @test Formulas.tenths(0.0) !== 1 / 10 + 2 / 10
end

@testitem "An exact number takes the number type that it operates on" setup = [
    ExactFormulas, SymbolicNumbers, Allocations
] begin
    # One polynomial with eight exact coefficients is evaluated on a `Float32`, a
    # `Float64`, a `Double64`, a `BigFloat`, a complex number, a dual number, and a symbolic
    # number.  The type of the result has to be the type of the number that went in, so
    # that nothing was promoted, and the value has to agree with the same polynomial in
    # `BigFloat`s of four times the precision.
    #
    # The tolerance is 16 units of rounding times the sum of the sizes of the terms.  Each
    # term is rounded at most seven times: twice or three times in its constant, at most
    # three times in the power of `x`, and once in the product.  The sum then rounds seven
    # times more.  Each rounding is at most half a unit, so the error is at most 7 units,
    # and 16 leaves a margin of two.  A constant evaluated in a narrower type would be
    # wrong by about 3e-8 of its term in `Float64` and by 1e-16 in `BigFloat`.  Even for
    # the smallest term, that is hundreds of times the tolerance in the first case and
    # 1e55 times in the second.
    using .ExactFormulas: Formulas, reference
    using .SymbolicNumbers: Symbolic, value
    using DoubleFloats: Double64
    using ForwardDiff: Dual, value as primal_value, partials

    for T ∈ (Float32, Float64, Double64, BigFloat)
        x = T(3) / 10
        y = Formulas.polynomial(x)
        expected, size = reference(x)
        @test y isa T
        @test abs(y - expected) ≤ 16 * eps(T) * size
    end

    # A bits type allocates nothing.  `Double64` is the type to watch: Julia's own
    # promotion of a rational or of `π` to it makes a `BigFloat` each time the code runs,
    # which is why the arithmetic converts exact numbers itself.
    for T ∈ (Float32, Float64, Double64)
        @test allocations(Formulas.polynomial, T(3) / 10) == 0
    end

    # A complex number: the real number type is that of its parts.
    z = 0.3 + 0.1im
    expected, size = reference(z)
    @test Formulas.polynomial(z) isa ComplexF64
    @test abs(Formulas.polynomial(z) - expected) ≤ 16 * eps(Float64) * size
    w = Formulas.complex_coefficient(0.3f0)
    @test w isa ComplexF32
    @test abs(w - ((2 + 3im) / 4 * 0.3 - 16π * im * 0.09)) ≤ 16 * eps(Float32) * 5

    # A dual number: its value is the `Float64` result bit for bit, because the same
    # operations are done on it, and its derivative is that of the polynomial.  The
    # derivative is compared with a difference quotient of the reference, whose step of
    # 1e-30 leaves an error of 1e-30 relative, far below the tolerance.
    x = 0.3
    y = Formulas.polynomial(Dual(x, 1.0))
    @test y isa Dual{Nothing,Float64,1}
    @test primal_value(y) === Formulas.polynomial(x)
    h = big"1e-30"
    slope = (reference(x + h)[1] - reference(x - h)[1]) / 2h
    @test abs(partials(y, 1) - slope) ≤ 16 * 8 * eps(Float64) * reference(x)[2] / x

    # A symbolic number: no float may enter, which the symbolic type enforces by refusing
    # one, and the recorded expression is the `BigFloat` computation itself, so its value
    # equals the direct result exactly.
    recorded = Formulas.polynomial(Symbolic(:x))
    @test recorded isa Symbolic
    @test value(recorded, BigFloat, (x=big"0.3",)) == Formulas.polynomial(big"0.3")
    @test value(recorded, Float64, (x=0.3,)) == Formulas.polynomial(0.3)

    # A constant vector of whole numbers is exact as well, so a ratio or `π` in front of it
    # is evaluated in the number type of `x`, and the results equal Julia's own `BigFloat`
    # arithmetic exactly.  One third rounded to a `Float64` on the way would be wrong by
    # 6e-17 of itself, which is about 1e60 units of rounding in a `BigFloat`.
    t = big"0.3"
    @test Formulas.scaled_vector(t) == [big(1) / 3 * t, 0, big(2) / 3 * t]
    @test Formulas.turned_vector(t) == [big(π) * t, 0, 2 * big(π) * t]
    @test Formulas.scaled_vector(0.3f0) isa Vector{Float32}
end

@testitem "For a bits type an exact constant is computed when the code is compiled" setup = [
    ExactFormulas
] begin
    # A formula is evaluated in the innermost loop of an evolution, so a constant such as
    # `√(15 / 14)` must not be computed there.  For a bits type such as `Float64`, the
    # compiler is told that it may evaluate an exact number when it compiles the code.  The
    # formula here adds eight products of an exact constant with `x`, and this item reads
    # the code that the compiler made of it: it has to consist of eight multiplications and
    # seven additions of floats and nothing else, with no call left of a logarithm, a
    # square root, or a power.  It must also allocate nothing.  A constant that is not
    # folded shows up as a call, and fails the count.
    using .ExactFormulas: Formulas

    called(statement) = nothing
    function called(statement::Expr)
        # CI tracks coverage, which adds one of these statements for each line of source.
        statement.head === :code_coverage_effect && return nothing
        statement.head === :call || return statement.head
        f = statement.args[1]
        return f isa GlobalRef ? getglobal(f.mod, f.name) : f
    end

    for T ∈ (Float64, Float32)
        code = only(Base.code_typed(Formulas.constants, (T,)))[1].code
        operations = filter(!isnothing, map(called, code))
        @test count(==(Core.Intrinsics.mul_float), operations) == 8
        @test count(==(Core.Intrinsics.add_float), operations) == 6
        @test count(==(Core.Intrinsics.sub_float), operations) == 1
        @test length(operations) == 15
        x = T(3) / 10
        Formulas.constants(x)
        @test (@allocated Formulas.constants(x)) == 0
    end
end

@testitem "A BigFloat constant follows the precision in force" setup = [ExactFormulas] begin
    # The precision of a `BigFloat` is a setting that can change between two calls, so an
    # exact constant must not be computed once and kept for that type.  This item evaluates
    # the same formula at five precisions in turn, going up and down, and compares each
    # result with one computed at four times that precision.  The tolerance is the 16 units
    # of rounding of the item above, at the precision in force.  A constant kept from the
    # 128 bits of the first round would be wrong by 1e-39 at 512 bits, where the tolerance
    # is 1e-153.
    using .ExactFormulas: Formulas, reference

    for bits ∈ (128, 512, 256, 1024, 64)
        setprecision(BigFloat, bits) do
            x = BigFloat(3) / 10
            y = Formulas.polynomial(x)
            expected, size = reference(x)
            @test precision(y) == bits
            @test abs(y - expected) ≤ 16 * eps(BigFloat) * size
        end
    end
end

@testitem "A coefficient that overflows a machine integer stays exact" setup = [
    ExactFormulas, Allocations
] begin
    # Julia's integers wrap around without a word: `typemax(Int) + 1` is negative.  A
    # coefficient of a high-order formula can exceed 2^63 on the way to a small result, as a
    # factorial does, and it would then be wrong with no sign of it.  So the exact
    # arithmetic checks every operation on integers and rationals, and where one overflows
    # it keeps the operation as an `Exact` number, to be evaluated in the number type of
    # the binary.  Each formula here overflows in a different operation.  Its result must
    # be an `Exact` number, and its value in `BigFloat` must agree with the same operations
    # in `BigInt`, which are exact, to within `ϵ = 32eps(BigFloat)`.  The largest error is
    # that of `(1/3)^41`, where the rounding of one third, at most half a unit, is
    # multiplied by 41 in the power.  A result that had wrapped around would be wrong by a
    # factor of order one, or in its sign.  The double factorial is tested at the last
    # argument that fits a machine integer and at the first that does not.
    using .ExactFormulas: Formulas
    using PostNewtonian: PNBase

    ϵ = 32eps(BigFloat)
    for (formula, value) ∈ (
        Formulas.sum_too_large => big(9223372036854775807) + 1,
        Formulas.difference_too_large => -big(9223372036854775807) - 2,
        Formulas.product_too_large => big(3037000500)^2,
        Formulas.negation_too_large => big(9223372036854775807) + 1,
        Formulas.power_too_large => big(2)^64,
        Formulas.denominator_too_large => 1 / big(3)^41,
        Formulas.complex_too_large => big(3037000500)^2 + 1,
        Formulas.factorial_too_large => factorial(big(21)),
    )
        @test formula() isa PNBase.Exact
        @test PNBase.inexact(BigFloat, formula()) ≈ value rtol = ϵ
    end
    @test Formulas.double_factorial(33) === Int(prod(big(1):2:33))
    @test Formulas.double_factorial(35) isa PNBase.Exact
    @test PNBase.inexact(BigFloat, Formulas.double_factorial(35)) == prod(big(1):2:35)
    @test_throws DomainError Formulas.double_factorial(-2)

    # The overflow is found when the code is compiled, so the type of a formula that meets
    # `x` is still known, and for a `Float64` the value of the coefficient is computed
    # then, so nothing is allocated.  `25! / 23!` is 600.  Its value in `Float64` is
    # rounded in the last three multiplications of `25!`, in the last of `23!`, and in the
    # ratio, so it agrees with 600 to within `ϵ = 8eps()`.
    ϵ = 8eps()
    @test @inferred(Formulas.factorial_ratio(0.5)) ≈ 300 rtol = ϵ
    @test allocations(Formulas.factorial_ratio, 0.5) == 0
end

@testitem "An exact number too large for its number type is an error" setup = [
    ExactFormulas
] begin
    # An exact number may be larger than any `Float64`: `171!` is about 1.2e309, and the
    # largest `Float64` is about 1.8e308.  Evaluated in `Float64`, it would be infinite,
    # and a ratio of two such numbers would be not a number, or zero where only the
    # denominator is infinite, which looks like a valid result.  So the value of an exact
    # number in a type of floats must be finite, or an `OverflowError` is raised.  A
    # `BigFloat` holds the same number.  Its value is a product of 171 factors, each of
    # whose 170 multiplications rounds by at most half a unit, so it agrees with Julia's
    # exact `factorial(big(171))` to within `ϵ = 86eps(BigFloat)`.
    using .ExactFormulas: Formulas

    @test_throws OverflowError Formulas.beyond_floats(0.5)
    ϵ = 86eps(BigFloat)
    x = big"0.5"
    @test Formulas.beyond_floats(x) ≈ factorial(big(171)) * x rtol = ϵ
end

@testitem "A power that is a ratio is a root and then a whole power" setup = [
    ExactFormulas, SymbolicNumbers
] begin
    # Papers write `x^(3/2)` and `x^(5/2)`.  The exponent is exact, so it is the rational
    # `3//2`, and the power is taken as the square root raised to the third power.  That
    # matters for a term of a series, whose power of `1/c` must stay a whole number, and it
    # is checked here on plain numbers: the result equals the root and the whole power
    # exactly, and the record of a symbolic number shows the same operations.  The sum is
    # also compared with the powers taken in floating point, within 8 units of rounding:
    # each of the three powers is rounded twice where the floating-point power is rounded
    # once, the sum is rounded three times, and the sum is about 1.
    using .ExactFormulas: Formulas
    using .SymbolicNumbers: Symbolic, value

    x = 0.7
    expected = sqrt(x)^3 + 2 * sqrt(x)^5 - cbrt(x) + x^2
    @test Formulas.half_powers(x) === expected
    @test abs(expected - (x^1.5 + 2 * x^2.5 - x^(1 / 3) + x^2)) ≤ 8 * eps(1.0)

    recorded = Formulas.half_powers(Symbolic(:x))
    @test value(recorded, Float64, (x=x,)) === expected
    @test occursin("sqrt", string(recorded.expression))
    @test !occursin("1.5", string(recorded.expression))

    # The root of a negative number is an error, as it is in Julia.
    @test_throws DomainError Formulas.half_powers(-0.7)
end
