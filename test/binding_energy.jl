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
