@testmodule NonspinningStates begin
    # A state of a quasicircular orbit without spins, for the tests of the package's
    # expressions in `src/pn_expressions`, whose complete orders differ for a binary without
    # spins.  The package's one state so far, `Quasicircular`, has the trait `AlignedSpins`.
    # This state stores the masses, `v`, and `Φ`, its frame turns about ẑ by `Φ`, as that of
    # `Quasicircular` does, its spins are zero vectors, and `swapped` exchanges its masses
    # and adds π to `Φ`, as for `Quasicircular`.  A binary of two black holes with
    # this state is made by `nonspinning(T)` from exact numbers in the number type `T`, with
    # the masses of `VocabularySamples`.
    using PostNewtonian: PostNewtonian, @formulas, Binary, BinaryState, BBH
    using PostNewtonian: NoSpins, NoneccentricOrbit

    struct Nonspinning{T} <: BinaryState{4,T}
        M₁::T
        M₂::T
        v::T
        Φ::T
    end
    PostNewtonian.spin_trait(::Type{<:Nonspinning}) = NoSpins
    PostNewtonian.orbit_trait(::Type{<:Nonspinning}) = NoneccentricOrbit
    function PostNewtonian.swapped(state::Nonspinning)
        return Nonspinning(state.M₂, state.M₁, state.v, state.Φ + π)
    end

    @formulas module NonspinningVariables
    import PostNewtonian: R, χ⃗₁, χ⃗₂, Φ, ℓ̂
    import Quaternionic: 𝐤
    import ..Nonspinning
    iscompatible(binary, approximation) = true
    @variable R(binary::Binary{<:Nonspinning}) = exp(Φ / 2 * 𝐤)
    @variable χ⃗₁(binary::Binary{<:Nonspinning}) = 0 * ℓ̂
    @variable χ⃗₂(binary::Binary{<:Nonspinning}) = 0 * ℓ̂
    end

    function nonspinning(T=Float64; M₁=6//10, M₂=4//10, v=1//4, Φ=1)
        return BBH(Nonspinning(T(M₁), T(M₂), T(v), T(Φ)))
    end
end

@testitem "The other expressions of the package have public ASCII names" begin
    # A caller who cannot type `Ω⃗ₚ` writes `Omega_p`.  This item lists the expressions that
    # have two names, apart from the energy, its derivative, and the flux, which have items
    # of their own.  It checks that each pair of names is one quantity, that each spelling
    # is found from the other, and that both names are public but not exported.  A failure
    # means that a name is missing from the public names, is exported, or reaches a
    # different quantity.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    pairs = (
        :γₚₙ′ => :inverse_separation_deriv,
        :r′ => :separation_deriv,
        :Ω⃗ᵪ₁ => :Omega_chi1,
        :Ω⃗ᵪ₂ => :Omega_chi2,
        :Ω⃗ₚ => :Omega_p,
        :Ṁ₁ => :M1_dot,
        :Ṁ₂ => :M2_dot,
        :Ṡ₁ => :S1_dot,
        :Ṡ₂ => :S2_dot,
        :χ⃗̇ₐ₁ => :chi1_dot_absorbed,
        :χ⃗̇ₐ₂ => :chi2_dot_absorbed,
        :Ω_ISCO => :Omega_ISCO,
        :τ => :estimated_time_to_merger,
        :Ω_ud₊ => :Omega_ud_plus,
        :Ω_ud₋ => :Omega_ud_minus,
    )
    for (unicode, ascii) ∈ pairs
        @test getglobal(PostNewtonian, ascii) === getglobal(PostNewtonian, unicode)
        @test ascii_name(unicode) === ascii
        @test unicode_name(ascii) === unicode
        for name ∈ (unicode, ascii)
            @test Base.ispublic(PostNewtonian, name)
            @test !Base.isexported(PostNewtonian, name)
        end
    end
end
