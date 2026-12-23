# The rates of change of `v` for TaylorT1, TaylorT4, and TaylorT5: the balance equation,
# `dℰ/dt = -(ℱ + Ṁ₁ + Ṁ₂)`, with its series truncated in three different places.

"""
    TaylorTRates

The formula module of the rates of change of [`v`](@ref PostNewtonian.v) under the TaylorT
schemes, whose domain is every binary on a noneccentric orbit.

Each rate comes from the balance equation, `dℰ/dt = -(ℱ + Ṁ₁ + Ṁ₂)`: the binding energy
[`ℰ`](@ref) decreases at the rate [`ℱ`](@ref) at which the binary radiates energy and at the
rates [`Ṁ₁`](@ref) and [`Ṁ₂`](@ref) at which the horizons of the black holes absorb it, so
that `v̇ = -(ℱ + Ṁ₁ + Ṁ₂) / ℰ′`, where [`ℰ′`](@ref) is the derivative of `ℰ` with respect to
`v`.  The schemes differ only in where the series of that ratio is truncated.  The package
has the rates of absorption only for a binary of two black holes, so one with a neutron star
is refused.
"""
@formulas module TaylorTRates
import PostNewtonian: ℱ, ℰ′, Ṁ₁, Ṁ₂, 𝐓

iscompatible(binary, approximation) = isnoneccentric(binary)

"""
    v̇ₜ₁(binary, approximation)
    TaylorT1_v_dot(binary, approximation)

The rate of change of [`v`](@ref PostNewtonian.v) under the TaylorT1 scheme,
`v̇ = -(ℱ + Ṁ₁ + Ṁ₂) / ℰ′`, in which the value of each series is computed first, and then
their ratio.

Each of [`ℱ`](@ref), [`Ṁ₁`](@ref), [`Ṁ₂`](@ref), and [`ℰ′`](@ref) is truncated at its own
order under `approximation`.  The rates of absorption begin 2.5PN after the flux, so at the
leading order, `v̇ = (32/5) c³ ν v⁹ / (G M)`.
"""
@pn_expression v̇ₜ₁, TaylorT1_v_dot = -(ℱ + Ṁ₁ + Ṁ₂) / ℰ′
dimension(::typeof(v̇ₜ₁)) = 𝐓^-1

"""
    v̇ₜ₄(binary, approximation)
    TaylorT4_v_dot(binary, approximation)

The rate of change of [`v`](@ref PostNewtonian.v) under the TaylorT4 scheme, in which the
ratio `-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′` is expanded as one series in `1/c`, truncated at the order of
`approximation`, and then evaluated.

The ratio of two series has infinitely many terms, so with every known term the series is
carried to the highest power that is present in its operands, as described in the
docstring of [`@pn_expansion`](@ref PostNewtonian.@pn_expansion).  So TaylorT4 does not
approach TaylorT1 as more terms are kept.

A coefficient of the ratio holds coefficients of all four series, so the ratio is complete
only through the lowest of their complete orders, at which it stops under
[`TruncateIncomplete`](@ref PostNewtonian.TruncateIncomplete).  For a state without spins or
with spins along `ℓ̂`, that is 2.5PN, from the rates of absorption.  For a state whose spins
may point in any direction, it is 1.5PN, from `ℱ` and `ℰ′`.  The absorption begins at 2.5PN,
so the rate of such a binary then leaves it out, although [`v̇ₜ₁`](@ref), in which each
series stops at its own complete order, includes it.
"""
@pn_expression v̇ₜ₄, TaylorT4_v_dot = @pn_expansion(-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′)
dimension(::typeof(v̇ₜ₄)) = 𝐓^-1

"""
    v̇ₜ₅(binary, approximation)
    TaylorT5_v_dot(binary, approximation)

The rate of change of [`v`](@ref PostNewtonian.v) under the TaylorT5 scheme, introduced in
Eq. (3.5) of [Ajith2011](@citet): the reciprocal of the series of `-ℰ′ / (ℱ + Ṁ₁ + Ṁ₂)`,
which is `dt/dv`, truncated at the order of `approximation`, and complete through the same
order, as for [`v̇ₜ₄`](@ref).
"""
@pn_expression v̇ₜ₅, TaylorT5_v_dot = 1 / @pn_expansion(-ℰ′ / (ℱ + Ṁ₁ + Ṁ₂))
dimension(::typeof(v̇ₜ₅)) = 𝐓^-1

# The lowest of the complete orders of the four series in the ratio, read from their own
# declarations.
function complete_order(::Union{typeof(v̇ₜ₄),typeof(v̇ₜ₅)}, spins::Type, orbit::Type)
    return min(
        complete_order(ℱ, spins, orbit),
        complete_order(Ṁ₁, spins, orbit),
        complete_order(Ṁ₂, spins, orbit),
        complete_order(ℰ′, spins, orbit),
    )
end

end
