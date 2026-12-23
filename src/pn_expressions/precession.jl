# `Ω⃗ₚ`, the angular velocity of the frame of the binary, and `Ω⃗ᵪ₁` and `Ω⃗ᵪ₂`, the angular
# velocities at which the two spins precess.

import PostNewtonian: BoheEtAl2012, Kidder1995, Racine2008, 𝐀, 𝐓

"""
    Ω⃗ᵪ₁(binary, approximation)
    Omega_chi1(binary, approximation)

The angular velocity at which the spin of body 1 precesses, `χ̇⃗₁ = Ω⃗ᵪ₁ × χ⃗₁`, as a
`QuatVec` of Quaternionic.

It is the spin–orbit precession of Eq. (4.5) of [BoheEtAl2012](@citet), plus the
spin–spin term of Eq. (2.4a) of [Kidder1995](@citet) and the quadrupole–monopole term of
Eq. (2.7) of [Racine2008](@citet).  Neither of the last two papers prints a series, and each
term stands half an order beyond the first term of Eq. (4.5), where it is placed.  Without
spins the precession is complete through 2PN beyond its first term, and with spins through
1PN, because the spin–spin terms at 1.5PN are not in any of the reference modules.

Racine's term is that of the quadrupole of a black hole, so a binary with a neutron star
raises [`IncompatibleBinary`](@ref PostNewtonian.IncompatibleBinary) at every order, even
where the term is truncated.

The terms of Kidder and Racine are in proportion to `1/r³`, and they use the separation
[`r`](@ref) of the approximation, where earlier versions of this package used the Newtonian
`G M / v²`.  So from 1PN on the values differ from those of earlier versions, the most in
the components across `ℓ̂`: at 3PN, for one of the binaries on which the two were compared,
by 19% at `v = 0.25` and by 45% at `v = 0.375`.
"""
@pn_expression Ω⃗ᵪ₁, Omega_chi1 = @pn_expansion(
    BoheEtAl2012.Ω⃗₁ + (Kidder1995.Ω⃗₁ₛₛ + Racine2008.Ω⃗₁) / c
)
complete_order(::typeof(Ω⃗ᵪ₁), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 2
complete_order(::typeof(Ω⃗ᵪ₁), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 1
dimension(::typeof(Ω⃗ᵪ₁)) = 𝐀 / 𝐓

"""
    Ω⃗ᵪ₂(binary, approximation)
    Omega_chi2(binary, approximation)

The angular velocity at which the spin of body 2 precesses, `χ̇⃗₂ = Ω⃗ᵪ₂ × χ⃗₂`, from the same
papers as [`Ω⃗ᵪ₁`](@ref), and with the same complete orders, the same separation, and the
same refusal of a binary with a neutron star.
"""
@pn_expression Ω⃗ᵪ₂, Omega_chi2 = @pn_expansion(
    BoheEtAl2012.Ω⃗₂ + (Kidder1995.Ω⃗₂ₛₛ + Racine2008.Ω⃗₂) / c
)
complete_order(::typeof(Ω⃗ᵪ₂), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 2
complete_order(::typeof(Ω⃗ᵪ₂), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 1
dimension(::typeof(Ω⃗ᵪ₂)) = 𝐀 / 𝐓
