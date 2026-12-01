#= #

The most stringent test of the macros comes in `𝓔′`, because we have a typical PN
expression in `𝓔` (which is already a reasonable test of the macros), then we evaluate it
symbolically, differentiate that symbolically, convert it back to a piece of code, apply
`@pn_expansion`, and then wrap it up in a function to which we apply `@pn_expression` again.

So this test does all that a little more manually and compares the results at each order.

# =#

@testitem "binding_energy" begin
    using DoubleFloats: Double64
    using Random: Xoshiro

    include("binding_energy_reference.jl")

    rng = Xoshiro(1234)

    for PNOrder ∈ (0 // 2):(1 // 2):(13 // 2)
        for T ∈ [Float32, Float64, Double64]
            v = T(1//10)
            for _ ∈ 1:100
                numpn = rand(rng, NSNS; v, PNOrder)
                ϵ = 2eps(PostNewtonian.μ(numpn) * v^2)
                @test 𝓔(numpn) ≈ be(numpn, false) atol = ϵ rtol = 3eps(T)
                @test 𝓔′(numpn) ≈ be(numpn, true) atol = ϵ rtol = 5eps(T)
            end
        end
    end
end

@testitem "binding_energy_symbolics" begin
    using Symbolics
    using DoubleFloats: Double64
    using Random: Xoshiro

    include("binding_energy_reference.jl")

    rng = Xoshiro(1234)

    for PNOrder ∈ [(0 // 2):(1 // 2):(13 // 2); 1_000//2]
        for T ∈ [Float32, Float64, Double64]
            v = T(1//10)
            for _ ∈ 1:100
                numpn = rand(rng, NSNS; v, PNOrder)
                ϵ = 2eps(PostNewtonian.μ(numpn) * v^2)
                @test 𝓔′(numpn, Val(:Symbolics)) ≈ 𝓔′(numpn) atol = ϵ rtol = 3eps(T)
            end
        end
    end
end

@testitem "𝓔′ and orbital_evolution work with BigFloat" begin
    # The generated code of 𝓔′ filled an `MVector`, whose elements StaticArrays cannot set
    # when the element type is not a bits type, so `𝓔′`, and every evolution, failed for
    # `BigFloat`.  The values must agree with those for `Double64` to its precision, about
    # 1e-32.
    using DoubleFloats: Double64
    function pnsystem(T)
        return BBH(;
            M₁=T(0.4), M₂=T(0.6), χ⃗₁=T[0.0, 0.5, 0.8], χ⃗₂=T[0.8, 0.0, 0.5], v=T(0.2)
        )
    end
    big, double = pnsystem(BigFloat), pnsystem(Double64)
    @test 𝓔′(big) isa BigFloat
    @test 𝓔′(big) ≈ 𝓔′(double) rtol = 1e-30
    @test sum(𝓔′(big; pn_expansion_reducer=Val(identity))) ≈ 𝓔′(big) rtol = 1e-70

    # A short evolution, with tolerances loose enough to take only a few steps, must reach
    # its final frequency.
    T = BigFloat
    inspiral = orbital_evolution(
        T(0.4),
        T(0.6),
        T[0.0, 0.5, 0.8],
        T[0.8, 0.0, 0.5],
        T(0.05);
        Ωₑ=T(0.052),
        reltol=T(1e-12),
        abstol=T(1e-12),
        quiet=true,
    )
    @test eltype(inspiral.u[end]) == BigFloat
    @test inspiral[:v][end] ≈ PostNewtonian.v(; Ω=T(0.052), M=T(1)) rtol = 1e-12
end

@testitem "𝓔 has the published coefficients at 5PN and 6PN" begin
    # The binding energy is E = −(μ v²/2) [1 + Σₖ eₖ vᵏ], and from 4PN on, each eₖ has a
    # term proportional to ln x = 2 ln v.  For nonspinning black holes, eₖ = Aₖ + Bₖ ln x,
    # so eₖ at two speeds gives Aₖ and Bₖ.
    #
    # Eq. (4.1) of Blanchet et al. (2019), arXiv:1912.12359, gives every Bₖ through 6PN,
    # independently of the effective-one-body constants from which `𝓔` builds its 5PN and
    # 6PN terms; the 6PN value checks a₇ˡⁿ¹.  The value of a₆ᶜ¹ used here doesn't appear as
    # part of Aₖ in any paper, so it is compared with Eq. (74) of Bini and Damour (2013b),
    # arXiv:1312.2503v2, with a₆ᶜ¹ written out from Eq. (6.6) of Porto and Riva (2026),
    # arXiv:2604.09545v3, and Table IV of Bini et al. (2020), arXiv:2003.11891.
    #
    # The values are computed with `Double64` and agree to about 1e-30, so the test detects
    # a relative error larger than 1e-24 in any of these coefficients.
    using DoubleFloats: Double64
    T = Double64

    function bracket_coefficient(M₁, M₂, v, k)
        s = BBH(; M₁, M₂, χ⃗₁=zeros(T, 3), χ⃗₂=zeros(T, 3), v)
        e = 𝓔(s; pn_expansion_reducer=Val(identity))
        return e.coeffs[k + 1] / (e.coeffs[1] * PostNewtonian.v(s)^k)
    end
    v₁, v₂ = T(1//10), T(1//5)
    function log_coefficient(M₁, M₂, k)
        return (bracket_coefficient(M₁, M₂, v₁, k) - bracket_coefficient(M₁, M₂, v₂, k)) /
               (2log(v₁) - 2log(v₂))
    end
    function plain_coefficient(M₁, M₂, k)
        return bracket_coefficient(M₁, M₂, v₁, k) - 2log(v₁) * log_coefficient(M₁, M₂, k)
    end

    π′, γₑ, ln2, ln3 = T(π), T(Base.MathConstants.eulergamma), log(T(2)), log(T(3))
    a₆ˡᵒᶜ = -T(1718599) / 1575 + 25911π′^2 / 256  # Porto and Riva, Eq. (6.6), ν²
    a₆ⁿˡ = T(64) / 5 - 288γₑ / 5 + 928ln2 / 35 - 972ln3 / 7  # Bini et al., Table IV, ν²
    function A₅(ν)
        return -T(45927) / 512 +
               (
                   -T(228916843) / 115200 - 9976γₑ / 35 + 729ln3 / 7 - 23672ln2 / 35 +
                   126779π′^2 / 512
               )ν +
               (
                   -21337π′^2 / 1024 - 896ln2 / 5 - 448γₑ / 5 +
                   T(893429) / 2880 +
                   3(a₆ˡᵒᶜ + a₆ⁿˡ)
               )ν^2 +
               (T(69423) / 512 + 12 - 1353π′^2 / 256)ν^3 +
               55ν^4 / 512 +
               ν^5 / 512
    end

    for M₁ ∈ T[1 // 2, 3 // 10, 1 // 10]
        M₂ = 1 - M₁
        ν = M₁ * M₂
        @test log_coefficient(M₁, M₂, 8) ≈ 448ν / 15 rtol = 1e-24
        @test log_coefficient(M₁, M₂, 10) ≈ -4988ν / 35 - 656ν^2 / 5 rtol = 1e-24
        @test log_coefficient(M₁, M₂, 12) ≈
            -1967284ν / 8505 + 914782ν^2 / 945 + 32384ν^3 / 135 rtol = 1e-24
        @test plain_coefficient(M₁, M₂, 10) ≈ A₅(ν) rtol = 1e-24
    end
end
