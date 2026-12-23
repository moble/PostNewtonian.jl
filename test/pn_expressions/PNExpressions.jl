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
