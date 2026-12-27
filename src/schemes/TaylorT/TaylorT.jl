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

@testitem "TaylorT1 upholds the contract of a scheme" begin
    # `check_scheme` checks the contract of a scheme on sample binaries: its approximation
    # is an `Approximation`, and on each sample its tangent has the type of the state,
    # finite numbers, and a type that the compiler infers, and its termination gives named
    # numbers that include the validity of the binary.  The samples are binaries of
    # `Quasicircular`, the one state for which the tangent of TaylorT1 is written, with
    # unequal masses and spins and with equal masses without spins, with and without the
    # bodies of `BBH`, in four number types, under 0PN, 3.5PN, and every known term.  An
    # empty list means that TaylorT1 upholds the contract, and otherwise each problem is
    # described in a sentence of the list.
    using DoubleFloats: Double64
    using PostNewtonian: check_scheme

    states = ((6//10, 4//10, 3//10, -1//5, 1//4, 1), (1//2, 1//2, 0, 0, 1//5, 0))
    samples = [
        bodies(Binary(Quasicircular(T.(state)...))) for
        T ∈ (Float32, Float64, Double64, BigFloat),
        state ∈ states,
        bodies ∈ (identity, binary -> BBH(binary.state))
    ]
    for approximation ∈ (PNApproximation(0), PNApproximation(7//2), PNApproximation())
        @test isempty(check_scheme(TaylorT1(approximation), samples...))
    end
end
