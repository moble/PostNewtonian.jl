@testmodule ReferenceSamples begin
    # The binaries and approximations of the test items that check the contracts of the
    # reference modules in `src/references`.  Masses are in units of the total mass, and
    # `v = 1/4`, so the Newtonian separation is 16; the approximations supply that as `r`,
    # and `3/2` as the constant `r₀′` of Bohé et al. (2012), until each has a formula.  The
    # stars of `small_κ` have `κ₁ κ₂ < 1`, where the effective spins of Buonanno et al.
    # (2012) are real.  The states of the package don't describe eccentric or unbound
    # orbits yet, so a state of this module, `Orbiting`, does, with a parameter for the
    # trait of its spins; it stores only `v` and `Φ`, so its binaries are used only outside
    # a domain.  An eccentric binary with aligned spins, one without spins, and one of two
    # black holes are refused only for their orbit by a domain that admits the rest, so
    # each shows that `isnoneccentric` is in that domain.  The four functions that Bini and
    # Damour (2013b) leave undetermined are given exact values in `undetermined`.
    using PostNewtonian:
        PostNewtonian, Binary, BinaryState, BBH, BHNS, NSNS, PNApproximation
    using PostNewtonian: ADM, CanonicalNewtonWigner, r, r₀′
    using PostNewtonian: GenericSpins, AlignedSpins, NoSpins, Bound, AnyOrbit
    using PostNewtonian.BiniDamour2013b: a₆ᶜ¹, a₆₅ᶜ¹, a₇ᶜ¹, a₇ˡⁿ¹
    using Quaternionic: Rotor

    const aligned_spins = BBH(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1)
    const equal_masses = BBH(; M₁=0.5, M₂=0.5, χ₁ˡ=0.3, χ₂ˡ=0.3, v=0.25, Φ=1)
    const precessing = BBH(;
        M₁=0.6,
        M₂=0.4,
        χ⃗₁=(0.1, 0.2, 0.3),
        χ⃗₂=(-0.2, 0.1, -0.1),
        R=Rotor(1, 2, 3, 4),
        v=0.25,
        Φ=1,
    )
    const with_star = BHNS(;
        M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1, Λ₂=400, κ₂=6.2, λ₂=12.1
    )
    const two_stars = NSNS(;
        M₁=0.6,
        M₂=0.4,
        χ₁ˡ=0.1,
        χ₂ˡ=-0.05,
        v=0.25,
        Φ=1,
        Λ₁=300,
        κ₁=5.5,
        λ₁=10.5,
        Λ₂=400,
        κ₂=6.2,
        λ₂=12.1,
    )
    const small_κ = NSNS(;
        M₁=0.6,
        M₂=0.4,
        χ₁ˡ=0.1,
        χ₂ˡ=-0.05,
        v=0.25,
        Φ=1,
        Λ₁=300,
        κ₁=0.5,
        λ₁=10.5,
        Λ₂=400,
        κ₂=1.5,
        λ₂=12.1,
    )
    const without_bodies = Binary(aligned_spins.state)

    struct Orbiting{Sp,Or,T} <: BinaryState{2,T}
        v::T
        Φ::T
    end
    PostNewtonian.spin_trait(::Type{<:Orbiting{Sp}}) where {Sp} = Sp
    PostNewtonian.orbit_trait(::Type{<:Orbiting{Sp,Or}}) where {Sp,Or} = Or
    const eccentric = Binary(Orbiting{GenericSpins,Bound,Float64}(0.25, 1.0))
    const unbound = Binary(Orbiting{GenericSpins,AnyOrbit,Float64}(0.25, 1.0))
    const eccentric_aligned = Binary(Orbiting{AlignedSpins,Bound,Float64}(0.25, 1.0))
    const eccentric_nonspinning = Binary(Orbiting{NoSpins,Bound,Float64}(0.25, 1.0))
    const eccentric_black_holes = BBH(Orbiting{GenericSpins,Bound,Float64}(0.25, 1.0))

    const harmonic = PNApproximation(r => 16, r₀′ => 3//2)
    const adm = PNApproximation(r => 16, r₀′ => 3//2; coordinates=ADM())
    const canonical = PNApproximation(
        r => 16, r₀′ => 3//2; spin_variables=CanonicalNewtonWigner()
    )
    const undetermined = (a₆ᶜ¹ => 1//2, a₆₅ᶜ¹ => 1//3, a₇ᶜ¹ => 1//5, a₇ˡⁿ¹ => 1//7)
end
