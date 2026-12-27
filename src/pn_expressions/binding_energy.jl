# `ℰ`, the binding energy, and `ℰ′`, its derivative with respect to `v`, which is made with
# `Derivative`.

import PostNewtonian: BoheEtAl2012, Derivative, v, 𝐌, 𝐋, 𝐓

"""
    ℰ(binary, approximation)
    binding_energy(binary, approximation)

The binding energy of a binary on a quasicircular orbit: its conserved energy minus the rest
masses of the bodies.

For now it is the energy of Eq. (4.6) of [BoheEtAl2012](@citet), with the terms without
spins through 3PN, which that paper takes from earlier work, and the spin–orbit terms
through 3.5PN.  The energy does not have a term without spins at 3.5PN, so for a binary
without spins the series is complete through 3.5PN.  With spins, the terms quadratic in the
spins, which begin at 2PN, are missing, so the series is complete through 1.5PN.  These
orders are declared with [`complete_order`](@ref).

Its derivative with respect to [`v`](@ref) is [`ℰ′`](@ref).
"""
@pn_expression ℰ, binding_energy = @pn_expansion(BoheEtAl2012.E)
complete_order(::typeof(ℰ), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 7 / 2
complete_order(::typeof(ℰ), ::Type{<:AlignedSpins}, ::Type{<:NoneccentricOrbit}) = 3 / 2
dimension(::typeof(ℰ)) = 𝐌 * 𝐋^2 / 𝐓^2

"""
    ℰ′(binary, approximation)
    binding_energy_deriv(binary, approximation)

The derivative of the binding energy [`ℰ`](@ref) with respect to [`v`](@ref), with the
other numbers that the state stores held fixed.

It is a [`Derivative`](@ref), taken with dual numbers from one evaluation of `ℰ`.  Its
series is the series of `ℰ` with each coefficient differentiated, and it is complete
through the same orders as that of `ℰ`.
"""
@pn_expression ℰ′, binding_energy_deriv = Derivative(ℰ, v)
