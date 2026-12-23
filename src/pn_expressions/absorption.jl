# `Ṁ₁` and `Ṁ₂`, the rates at which the bodies absorb energy, and `Ṡ₁` and `Ṡ₂`, the rates
# at which they absorb angular momentum.
#
# They enter the balance equation beside the flux, and their series start at 2.5PN relative
# to it, so they are placed with `/ c^5`.

import PostNewtonian: Alvi2001, 𝐌, 𝐋, 𝐓, 𝐀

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
dimension(::typeof(Ṡ₁)) = 𝐌 * 𝐋^3 / (𝐓^3 * 𝐀)

"""
    Ṡ₂(binary, approximation)
    S2_dot(binary, approximation)

The rate at which the horizon of black hole 2 absorbs angular momentum, as for
[`Ṡ₁`](@ref).
"""
@pn_expression Ṡ₂, S2_dot = @pn_expansion(Alvi2001.Ṡ₂)
complete_order(::typeof(Ṡ₂), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 0
dimension(::typeof(Ṡ₂)) = 𝐌 * 𝐋^3 / (𝐓^3 * 𝐀)
