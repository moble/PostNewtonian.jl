# The TaylorT1, TaylorT4, and TaylorT5 schemes, which differ only in how v̇ is computed.

"""
    TaylorT1(approximation)

The scheme in which the rate of change of [`v`](@ref) is [`v̇ₜ₁`](@ref), the ratio
`-ℱ / ℰ′` of the values of two series, each truncated under `approximation`.

The phase [`Φ`](@ref) advances at the rate [`Ω`](@ref).  The masses and the spins are
constant: spins along `ℓ̂` do not precess, and the energy and the angular momentum that the
horizons absorb are not included yet.  The [`tangent`](@ref) is written for a binary whose
state is [`Quasicircular`](@ref).
"""
struct TaylorT1{A<:Approximation} <: Scheme
    approximation::A
end

approximation(scheme::TaylorT1) = scheme.approximation

function tangent(binary::Binary{<:Quasicircular}, scheme::TaylorT1)
    return tangent(
        binary,
        v => v̇ₜ₁(binary, approximation(scheme)),
        Φ => Ω(binary, approximation(scheme)),
    )
end
