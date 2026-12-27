@testitem "Dimension has exact products, quotients, and powers" begin
    # A `Dimension` is the list of integer exponents of mass `𝐌`, length `𝐋`, time `𝐓`, and
    # angle `𝐀`.  This item checks products, quotients, the inverse, and integer powers by
    # comparing their exponents with the ones written out, and checks that equality is that
    # of the exponents and that `exponents` gives them in order.  Every comparison is exact,
    # so an exponent that is off by one fails.
    using PostNewtonian: Dimension, exponents, 𝐌, 𝐋, 𝐓, 𝐀, Dimensionless

    @test exponents(Dimension(1, 2, 3, 4)) === (1, 2, 3, 4)
    @test 𝐌 * 𝐋^2 / 𝐓^2 === Dimension(1, 2, -2, 0)
    @test 𝐀 / 𝐓 === Dimension(0, 0, -1, 1)
    @test 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀) === Dimension(1, 3, -2, -1)
    @test inv(𝐋^3 / (𝐌 * 𝐓^2)) === Dimension(1, -3, 2, 0)
    @test 𝐓^-1 === inv(𝐓)
    @test 𝐋^0 === Dimensionless
    @test (𝐌 * 𝐋)^3 === 𝐌^3 * 𝐋^3
    @test 𝐌 / 𝐌 === Dimensionless
    @test 𝐌 * 𝐋 == 𝐋 * 𝐌
    @test 𝐌 != 𝐋
    @test 𝐀 != Dimensionless
end

@testitem "Dimension prints as the code that makes it" begin
    # A dimension prints as a product of positive powers, over a product of negative powers
    # in parentheses when there are two or more, in the order mass, length, time, angle.
    # Without a positive power, the negative powers are printed as they are, and the
    # dimension of a pure number prints as `Dimensionless`.  This item compares each
    # printed form exactly with the expected text, and checks that parsing and evaluating
    # that text gives the dimension back, so that a printed dimension can be pasted as code.
    using PostNewtonian: Dimension, 𝐌, 𝐋, 𝐓, 𝐀, Dimensionless

    printed = [
        𝐌 => "𝐌",
        𝐌 * 𝐋^2 / 𝐓^2 => "𝐌 * 𝐋^2 / 𝐓^2",
        𝐀 / 𝐓 => "𝐀 / 𝐓",
        𝐋^3 / (𝐌 * 𝐓^2) => "𝐋^3 / (𝐌 * 𝐓^2)",
        𝐌 * 𝐋^3 / (𝐓^2 * 𝐀) => "𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)",
        𝐓^-1 => "𝐓^-1",
        inv(𝐌 * 𝐓^2) => "𝐌^-1 * 𝐓^-2",
        Dimensionless => "Dimensionless",
    ]
    for (d, text) ∈ printed
        @test repr(d) == text
        @test repr(MIME("text/plain"), d) == text
        @test eval(Meta.parse(text)) === d
    end
end

@testitem "mass_dimension is the power of the mass with G = c = 1" begin
    # With `G = c = 1`, a length and a time are measured in the unit of mass, and an angle
    # does not change with that unit, so `mass_dimension` is the sum of the exponents of
    # mass, length, and time.  The absolute tolerance of an evolution is made from it.
    # This item checks it exactly for each base dimension, for an angular frequency, for
    # an energy, and for the dimensions of `G` and `c`, which must be 0 because both are 1.
    using PostNewtonian: mass_dimension, 𝐌, 𝐋, 𝐓, 𝐀, Dimensionless

    @test mass_dimension(𝐌) === 1
    @test mass_dimension(𝐋) === 1
    @test mass_dimension(𝐓) === 1
    @test mass_dimension(𝐀) === 0
    @test mass_dimension(Dimensionless) === 0
    @test mass_dimension(𝐀 / 𝐓) === -1
    @test mass_dimension(𝐌 * 𝐋^2 / 𝐓^2) === 1
    @test mass_dimension(𝐋^3 / (𝐌 * 𝐓^2)) === 0
    @test mass_dimension(𝐋 / 𝐓) === 0
end
