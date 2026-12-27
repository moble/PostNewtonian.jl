# The rates of change of `v` for TaylorT1, TaylorT4, and TaylorT5: the balance equation,
# `dℰ/dt = -(ℱ + Ṁ₁ + Ṁ₂)`, with its series truncated in three different places.

"""
    TaylorTRates

The formula module of the rates of change of [`v`](@ref PostNewtonian.v) under the TaylorT
schemes, whose domain is every binary on a noneccentric orbit.

Each rate comes from the balance equation, `dℰ/dt = -ℱ`: the binding energy [`ℰ`](@ref)
decreases at the rate [`ℱ`](@ref) at which the binary radiates energy, so that
`v̇ = -ℱ / ℰ′`, where [`ℰ′`](@ref) is the derivative of `ℰ` with respect to `v`.  The schemes
differ only in where the series of that ratio is truncated.  The energy that the horizons
of black holes absorb is not included yet.
"""
@formulas module TaylorTRates
import PostNewtonian: ℱ, ℰ′, 𝐓

iscompatible(binary, approximation) = isnoneccentric(binary)

"""
    v̇ₜ₁(binary, approximation)
    TaylorT1_v_dot(binary, approximation)

The rate of change of [`v`](@ref PostNewtonian.v) under the TaylorT1 scheme,
`v̇ = -ℱ / ℰ′`, in which the value of each series is computed first, and then their ratio.

Each of [`ℱ`](@ref) and [`ℰ′`](@ref) is truncated at its own order under `approximation`.
At the leading order, `v̇ = (32/5) c³ ν v⁹ / (G M)`.
"""
@pn_expression v̇ₜ₁, TaylorT1_v_dot = -ℱ / ℰ′
dimension(::typeof(v̇ₜ₁)) = 𝐓^-1

end
