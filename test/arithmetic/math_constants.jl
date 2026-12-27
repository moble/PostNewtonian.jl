@testitem "The constants agree with their printed digits" begin
    # Euler's constant and `ζ(3)` are compared with their first 100 decimal digits, which
    # are the sequences A001620 and A002117 of the On-Line Encyclopedia of Integer Sequences.
    # At the default precision of 256 bits a `BigFloat` has 77 digits, and the tolerance is
    # 2 units of rounding: half a unit for the constant, and the rest for the conversion of
    # the decimal digits, which are themselves rounded to 256 bits.  A wrong digit anywhere
    # in the first 76 fails the test.  The `Float64` and `Float32` values must be the
    # nearest ones to the same digits, which is tested exactly.
    using PostNewtonian: γₑ, ζ

    digits_of_γₑ =
        "0.57721566490153286060651209008240243104215933593992" *
        "35988057672348848677267776646709369470632917467495"
    digits_of_ζ₃ =
        "1.20205690315959428539973816151144999076498629234049" *
        "88817922715553418382057863130901864558736093352581"

    for (constant, digits) ∈ (γₑ => digits_of_γₑ, ζ(3) => digits_of_ζ₃)
        expected = parse(BigFloat, digits)
        @test abs(big(constant) - expected) ≤ 2 * eps(expected)
        @test Float64(constant) === Float64(expected)
        @test Float32(constant) === Float32(expected)
        @test constant isa AbstractIrrational
    end
    @test big(γₑ) == big(MathConstants.eulergamma)
end

@testitem "ζ(3) is correct at whatever precision is asked for" begin
    # Julia has no formula for `ζ(3)`, so the package sums Apéry's series to the precision
    # in force.  The digits of the item above reach only 77 places, so this item checks
    # higher precisions against a different series, that of Amdeberhan and Zeilberger,
    #
    #     ζ(3) = (1/64) Σₖ (-1)ᵏ (205k² + 250k + 77) (k!)¹⁰ / ((2k+1)!)⁵,
    #
    # in which each term is about 1/1024 of the one before.  It is summed here in exact
    # rationals to 220 terms, whose remainder is below 2^-2200, and then rounded once.  The
    # two series have no step in common, so an error in either shows.  The tolerance is one
    # unit of rounding at each of four precisions, which are taken out of order so that a
    # value kept from one precision would be seen at the next.
    using PostNewtonian: ζ

    amdeberhan_zeilberger = sum(0:220) do k
        n = big(k)
        (-1)^k * (205n^2 + 250n + 77) * factorial(n)^10 // (64 * factorial(2n + 1)^5)
    end

    for bits ∈ (512, 64, 2048, 256)
        setprecision(BigFloat, bits) do
            value = big(ζ(3))
            @test precision(value) == bits
            @test abs(value - BigFloat(amdeberhan_zeilberger)) ≤ eps(value)
        end
    end
end

@testitem "ζ is defined at 3 only" begin
    # `ζ` exists so that a formula can have `ζ(3)` as its paper prints it.  Any other
    # argument is an error and not a number computed some other way, because nothing has
    # checked such a number: `ζ(2)` in a formula should be typed as `π^2 / 6`.
    using PostNewtonian: ζ

    for n ∈ (-1, 0, 1, 2, 4, 5)
        @test_throws ArgumentError ζ(n)
    end
    @test_throws "Only ζ(3) is defined" ζ(5)
    @test_throws MethodError ζ(3.0)
end
