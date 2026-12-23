# `Ṁ₁` and `Ṁ₂`, the rates at which the bodies absorb energy, `Ṡ₁` and `Ṡ₂`, the rates at
# which they absorb angular momentum, and `χ⃗̇ₐ₁` and `χ⃗̇ₐ₂`, the rates at which that changes
# their spins.
#
# They enter the balance equation beside the flux, and their series start at 2.5PN relative
# to it, so they are placed with `/ c^5`.

import PostNewtonian: Alvi2001, M₁, M₂, χ⃗₁, χ⃗₂, swapped, 𝐌, 𝐋, 𝐓, 𝐀

"""
    Ṁ₁(binary, approximation)
    M1_dot(binary, approximation)

The rate at which the horizon of black hole 1 absorbs energy, from Eq. (21) of
[Alvi2001](@citet).

It enters the balance of energy beside the flux [`ℱ`](@ref), and is placed 2.5PN after the
first term of the flux, as Alvi's rates begin there.  The paper gives only the leading term,
so the series is complete through that order, 2.5PN.  Alvi's domain admits only binary
black holes, so a binary with a neutron star raises
[`IncompatibleBinary`](@ref PostNewtonian.IncompatibleBinary), even for the rate of its
black hole.  The paper requires an inclination of the orbit of at most about 20° to the
equator of each hole, which a domain cannot state, and a spin that lies exactly along `n̂`
gives `NaN`.  The four rates of Alvi stand in until the package has a reference module that
is meant to replace them.
"""
@pn_expression Ṁ₁, M1_dot = @pn_expansion(Alvi2001.Ṁ₁ / c^5)
complete_order(::typeof(Ṁ₁), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 5 / 2
dimension(::typeof(Ṁ₁)) = 𝐌 / 𝐓

"""
    Ṁ₂(binary, approximation)
    M2_dot(binary, approximation)

The rate at which the horizon of black hole 2 absorbs energy, as for [`Ṁ₁`](@ref).
"""
@pn_expression Ṁ₂, M2_dot = @pn_expansion(Alvi2001.Ṁ₂ / c^5)
complete_order(::typeof(Ṁ₂), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 5 / 2
dimension(::typeof(Ṁ₂)) = 𝐌 / 𝐓

"""
    Ṡ₁(binary, approximation)
    S1_dot(binary, approximation)

The rate at which the horizon of black hole 1 absorbs angular momentum, from Eq. (21) of
[Alvi2001](@citet), with the same domain and limits as [`Ṁ₁`](@ref).

The rate enters the evolution of the spin beside its precession, not the balance of energy,
so it is not placed relative to another series here; its series is complete through its
first term.
"""
@pn_expression Ṡ₁, S1_dot = @pn_expansion(Alvi2001.Ṡ₁)
complete_order(::typeof(Ṡ₁), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 0
dimension(::typeof(Ṡ₁)) = 𝐌 * 𝐋^2 / (𝐓^2 * 𝐀)

"""
    Ṡ₂(binary, approximation)
    S2_dot(binary, approximation)

The rate at which the horizon of black hole 2 absorbs angular momentum, as for
[`Ṡ₁`](@ref).
"""
@pn_expression Ṡ₂, S2_dot = @pn_expansion(Alvi2001.Ṡ₂)
complete_order(::typeof(Ṡ₂), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 0
dimension(::typeof(Ṡ₂)) = 𝐌 * 𝐋^2 / (𝐓^2 * 𝐀)

"""
    χ⃗̇ₐ₁(binary, approximation)
    chi1_dot_absorbed(binary, approximation)

The rate at which absorption at the horizon of black hole 1 changes its spin
[`χ⃗₁`](@ref), apart from the precession.

The spin is `S⃗₁ = G M₁² χ⃗₁ / c`, and [Alvi2001](@citet) gives the rate [`Ṡ₁`](@ref) of its
magnitude along the paper's direction of the spin, which is `ℓ̂` for a body without spin.
So the rate is `c Ṡ₁ / (G M₁²)` along that direction, less `2 Ṁ₁ χ⃗₁ / M₁`, the change of
`G M₁²` as the mass grows at the rate [`Ṁ₁`](@ref).  Neither term holds a coefficient of a
paper, and the domain and the complete orders are those of `Ṡ₁` and `Ṁ₁`.
"""
@pn_expression χ⃗̇ₐ₁, chi1_dot_absorbed = c * Ṡ₁ / (G * M₁^2) * Alvi2001.Ŝ₁ - 2 * Ṁ₁ / M₁ * χ⃗₁
# The rate of a pure number.  The formula sets 1 rad = 1, as the vocabulary's
# `S⃗₁ = G M₁² χ⃗₁ / c` does.
dimension(::typeof(χ⃗̇ₐ₁)) = 𝐓^-1

"""
    χ⃗̇ₐ₂(binary, approximation)
    chi2_dot_absorbed(binary, approximation)

The rate at which absorption at the horizon of black hole 2 changes its spin
[`χ⃗₂`](@ref), as for [`χ⃗̇ₐ₁`](@ref).
"""
@pn_expression χ⃗̇ₐ₂, chi2_dot_absorbed =
    c * Ṡ₂ / (G * M₂^2) * Alvi2001.Ŝ₁(swapped(binary)) - 2 * Ṁ₂ / M₂ * χ⃗₂
dimension(::typeof(χ⃗̇ₐ₂)) = 𝐓^-1
