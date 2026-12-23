# `Ω⃗ᵪ₁` and `Ω⃗ᵪ₂`, the angular velocities at which the two spins precess, and `Ω⃗ₚ`, the
# angular velocity at which `ℓ̂` precesses, so that the frame of the binary turns at
# `Ω⃗ₚ + Ω ℓ̂`.

import PostNewtonian: BoheEtAl2012, Kidder1995, Racine2008, L⃗_N, ℓ̂, 𝐀, 𝐓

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

"""
    ϖ⃗ₛₛ(binary, approximation)

The angular velocity whose cross product with [`L⃗_N`](@ref) is the part of the spin–spin
rate of change `L̇⃗_Nₛₛ` of Eq. (2.10) of [Racine2008](@citet) across `ℓ̂`,
`ϖ⃗ₛₛ = ℓ̂ × L̇⃗_Nₛₛ / |L⃗_N|`.

The conversion is the package's own algebra: since `L⃗_N = |L⃗_N| ℓ̂`, the rate `ϖ⃗ₛₛ × L⃗_N`
is the part of `L̇⃗_Nₛₛ` across `ℓ̂`.  It does not have a series.
"""
@pn_expression ϖ⃗ₛₛ = ℓ̂ × Racine2008.L̇⃗_Nₛₛ / √(L⃗_N ⋅ L⃗_N)
dimension(::typeof(ϖ⃗ₛₛ)) = 𝐀 / 𝐓

"""
    Ω⃗ₚ(binary, approximation)
    Omega_p(binary, approximation)

The angular velocity at which the direction [`ℓ̂`](@ref) of the orbital angular momentum
precesses, `ℓ̇̂ = Ω⃗ₚ × ℓ̂`, as a `QuatVec` of Quaternionic.  The frame of the binary turns at
`Ω⃗ₚ + Ω ℓ̂`.

It is the spin–orbit precession `ϖ⃗` of Eqs. (4.3) and (4.4) of [BoheEtAl2012](@citet),
whose factor `1 / (r ω)` holds the separation [`r`](@ref) of the approximation, plus the
spin–spin term of Eq. (2.10) of [Racine2008](@citet), as the angular velocity
[`ϖ⃗ₛₛ`](@ref PostNewtonian.PNExpressions.ϖ⃗ₛₛ), placed half an order beyond the first term
of `ϖ⃗`.  With spins it is complete through 1PN beyond its first term, because the
spin–spin terms at 1.5PN are not in any of the reference modules; without spins it is zero.
As for [`Ω⃗ᵪ₁`](@ref), a binary with a neutron star raises
[`IncompatibleBinary`](@ref PostNewtonian.IncompatibleBinary).

Racine's term is in proportion to `1/r⁵`, and it uses the separation [`r`](@ref) of the
approximation, where earlier versions of this package used the Newtonian `G M / v²`.  The
two terms of `Ω⃗ₚ` can nearly cancel, so the values can differ much from those of earlier
versions: at 6PN, for one of the binaries on which the two were compared, by 10% at
`v = 0.25` and by a factor of 9 at `v = 0.375`.
"""
@pn_expression Ω⃗ₚ, Omega_p = @pn_expansion(BoheEtAl2012.ϖ⃗ + ϖ⃗ₛₛ / c)
complete_order(::typeof(Ω⃗ₚ), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 1
dimension(::typeof(Ω⃗ₚ)) = 𝐀 / 𝐓
