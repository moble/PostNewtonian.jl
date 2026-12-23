@testitem "A strict number is a `BigFloat` that refuses to be rounded" begin
    # A `Strict` stores a `BigFloat`, performs each operation as `BigFloat` does, and
    # combines only with exact numbers: integers, rationals, and irrational constants.  This
    # item checks every operation of `Strict` on numbers made from an integer, a rational,
    # and `π`, against the same operation in `BigFloat`, with an integer power both literal
    # and not, as in `x^ℓ`, `exp` of a complex number and of a `QuatVec`, as the frame of a
    # binary needs, and a whole power of a complex number, as the modes of high `ℓ` need,
    # including one given as a `Bool`.  The comparisons are exact, because the two perform
    # the same operations.  It then checks that a float of any precision, `BigFloat`
    # included, raises an error when it meets a `Strict`, so that a single rounded number
    # anywhere in a formula is detected, however small its rounding.
    using PostNewtonian: Strict
    using Quaternionic: QuatVec, components

    exact(x) = Strict(x).value
    for (x, y) ∈ ((3, 1 // 7), (2 // 5, π), (π, 4))
        a, b = Strict(x), Strict(y)
        for operation ∈ (+, -, *, /, ^)
            @test operation(a, b) isa Strict
            @test operation(a, b).value == operation(exact(x), exact(y))
        end
        for operation ∈ (+, -, *, /)
            @test operation(a, y).value == operation(x, b).value == operation(a, b).value
        end
        @test (a^3).value == exact(x)^3
        @test (a^-2).value == exact(x)^-2
        n = 3
        @test (a^n).value == exact(x)^n
        for f ∈ (-, sqrt, cbrt, log, exp, sin, cos, abs)
            @test f(a).value == f(exact(x))
        end
        for comparison ∈ (==, <, <=, isless)
            @test comparison(a, b) == comparison(exact(x), exact(y))
        end
        @test isfinite(a)
        @test float(a) === a
    end
    @test π + Strict(1) isa Strict
    @test float(Strict) === Strict

    z = exp(Complex(Strict(3 // 7), Strict(π)))
    @test (real(z).value, imag(z).value) == reim(exp(Complex(exact(3 // 7), exact(π))))
    q = exp(QuatVec(Strict(3 // 7), Strict(π), Strict(1)))
    @test map(c -> c.value, components(q)) ==
        components(exp(QuatVec(exact(3 // 7), exact(π), exact(1))))
    for n ∈ (20, -3)
        w = Complex(Strict(3 // 7), Strict(π))^n
        @test (real(w).value, imag(w).value) == reim(Complex(exact(3 // 7), exact(π))^n)
    end
    @test z^true === z
    @test z^false == 1

    # Julia reports a failed promotion with either of two errors.  Base raises a number to
    # a rational power through a `Float64` exponent, which is refused too.
    Refused = Union{ErrorException,MethodError}
    for float ∈ (1.0, 1.0f0, big(1.0))
        @test_throws Refused Strict(1) + float
        @test_throws Refused float * Strict(1)
        @test_throws MethodError Strict(float)
    end
    @test_throws Refused Strict(2)^(1 // 7)
end
