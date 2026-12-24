# The TaylorT1, TaylorT4, and TaylorT5 schemes, which differ only in how v̇ is computed.

"""
    TaylorT

The family of schemes in which the rate of change of [`v`](@ref) comes from the balance of
energy, and the schemes differ only in where the series of that rate is truncated.

Each member holds an [`Approximation`](@ref), and [`v̇ₜ`](@ref)`(scheme)` is its rate of
`v`.  The [`tangent`](@ref) and the [`termination`](@ref) are written once for the family.

The absorption at the horizons of the bodies is in every tangent of the family.  Its rates,
such as [`Ṁ₁`](@ref), are those of [Alvi2001](@citet), and the package's module for that
paper admits only a binary of two black holes.  The tangent of a binary with a neutron star,
or of one without bodies, therefore raises an `ArgumentError`, at any order, so such a
binary can't be evolved yet under any of these schemes.
"""
abstract type TaylorT <: Scheme end

"""
    TaylorT1(approximation)

The scheme in which the rate of change of [`v`](@ref) is [`v̇ₜ₁`](@ref), the ratio
`-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′` of the values of series, each truncated under `approximation`.

The phase [`Φ`](@ref) advances at the rate [`Ω`](@ref).  The masses change at the rates
[`Ṁ₁`](@ref) and [`Ṁ₂`](@ref) at which the horizons absorb energy, and the spins at the
rates [`χ⃗̇ₐ₁`](@ref) and [`χ⃗̇ₐ₂`](@ref) at which they absorb angular momentum; spins along
`ℓ̂` do not precess.  The [`tangent`](@ref) is written for a binary whose state is
[`Quasicircular`](@ref) or [`Quasispherical`](@ref PostNewtonian.Quasispherical).  In the
second, each spin also precesses at [`Ω⃗ᵪ₁`](@ref) or [`Ω⃗ᵪ₂`](@ref), and the frame of the
binary turns at `Ω⃗ₚ + Ω ℓ̂`, where [`Ω⃗ₚ`](@ref) is the precession of `ℓ̂`.  The separation
[`r`](@ref) is solved once for each tangent, and the precession is evaluated at that value;
a separation that the approximation replaces is used as given.
"""
struct TaylorT1{A<:Approximation} <: TaylorT
    approximation::A
end

"""
    TaylorT4(approximation)

The scheme in which the rate of change of [`v`](@ref) is [`v̇ₜ₄`](@ref), the ratio
`-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′` expanded as one series and truncated under `approximation`, and
otherwise as [`TaylorT1`](@ref).
"""
struct TaylorT4{A<:Approximation} <: TaylorT
    approximation::A
end

"""
    TaylorT5(approximation)

The scheme in which the rate of change of [`v`](@ref) is [`v̇ₜ₅`](@ref), the reciprocal of
the series of `-ℰ′ / (ℱ + Ṁ₁ + Ṁ₂)` truncated under `approximation`, and otherwise as
[`TaylorT1`](@ref).
"""
struct TaylorT5{A<:Approximation} <: TaylorT
    approximation::A
end

approximation(scheme::TaylorT) = scheme.approximation

"""
    v̇ₜ(scheme)

The rate of change of [`v`](@ref) under a scheme of the [`TaylorT`](@ref) family, as a
quantity, such as [`v̇ₜ₁`](@ref) for [`TaylorT1`](@ref).
"""
function v̇ₜ end
v̇ₜ(::TaylorT1) = v̇ₜ₁
v̇ₜ(::TaylorT4) = v̇ₜ₄
v̇ₜ(::TaylorT5) = v̇ₜ₅

# The rates of absorption refuse any binary but one of two black holes by themselves, but
# only in an error of the scheme can the reason be given that it can't be evolved.
function check_bodies(binary)
    isbinaryblackhole(binary) || throw(
        ArgumentError(
            "\nEvery TaylorT scheme includes the absorption at the horizons\n" *
            "of the bodies, whose rates the package has only for a binary\n" *
            "of two black holes.  So a binary with a neutron star, or one\n" *
            "without bodies, cannot be evolved yet.\n" *
            "Binary: `$(typeof(binary))`\n" *
            "See the docstring of `TaylorT`, and \"How a binary is\n" *
            "evolved\" in the Design section of the documentation.",
        ),
    )
    return nothing
end

function tangent(binary::Binary{<:Quasicircular}, scheme::TaylorT)
    check_bodies(binary)
    a = approximation(scheme)
    return tangent(
        binary,
        M₁ => Ṁ₁(binary, a),
        M₂ => Ṁ₂(binary, a),
        χ₁ˡ => χ⃗̇ₐ₁(binary, a) ⋅ ℓ̂(binary),
        χ₂ˡ => χ⃗̇ₐ₂(binary, a) ⋅ ℓ̂(binary),
        v => v̇ₜ(scheme)(binary, a),
        Φ => Ω(binary, a),
    )
end

function tangent(binary::Binary{<:Quasispherical}, scheme::TaylorT)
    check_bodies(binary)
    a = approximation(scheme)
    # The separation is solved once, and the three rates of precession, each of which
    # depends on it, are evaluated with that value.
    a′ = PNExpressions.with_separation(a, r(binary, a))
    Ω⃗ = Ω⃗ₚ(binary, a′) + Ω(binary, a) * ℓ̂(binary)
    return tangent(
        binary,
        M₁ => Ṁ₁(binary, a),
        M₂ => Ṁ₂(binary, a),
        χ⃗₁ => Ω⃗ᵪ₁(binary, a′) × χ⃗₁(binary) + χ⃗̇ₐ₁(binary, a),
        χ⃗₂ => Ω⃗ᵪ₂(binary, a′) × χ⃗₂(binary) + χ⃗̇ₐ₂(binary, a),
        R => Ω⃗ * R(binary) / 2,
        v => v̇ₜ(scheme)(binary, a),
        Φ => Ω(binary, a),
    )
end

@testitem "The TaylorT schemes uphold the contract of a scheme" begin
    # `check_scheme` checks the contract of a scheme on sample binaries: its approximation
    # is an `Approximation`, and on each sample its tangent has the type of the state,
    # finite numbers, and a type that the compiler infers, and its termination gives named
    # numbers that include the validity of the binary.  The samples are binary black holes
    # of both states for which the tangent is written: of `Quasicircular`, one with unequal
    # masses and spins, and one with equal masses without spins; and of `Quasispherical`,
    # one whose spins precess, one with spins along `ℓ̂`, and one without spins.  Each is
    # given in four number types, to each of TaylorT1, TaylorT4, and TaylorT5, under 0PN,
    # 3.5PN, and every known term.  An empty list means that a scheme upholds the contract,
    # and otherwise each problem is described in a sentence of the list.  The check of the
    # values is only that they are finite; they are compared with others in
    # `test/schemes/TaylorT`.
    using DoubleFloats: Double64
    using PostNewtonian: check_scheme, Quasispherical, TaylorT4, TaylorT5

    aligned = ((6//10, 4//10, 3//10, -1//5, 1//4, 1), (1//2, 1//2, 0, 0, 1//5, 0))
    # The masses, the two spins, the rotor, `v`, and `Φ`.
    precessing = (
        (6//10, 4//10, 1//10, 2//10, 3//10, -2//10, 1//10, 4//10, 1, 2, 3, 4, 1//4, 1),
        (6//10, 4//10, 0, 0, 3//10, 0, 0, -1//5, 1, 0, 0, 0, 1//4, 1),
        (1//2, 1//2, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1//5, 0),
    )
    number_types = (Float32, Float64, Double64, BigFloat)
    samples = [
        BBH(State(T.(state)...)) for
        (State, states) ∈ ((Quasicircular, aligned), (Quasispherical, precessing)) for
        T ∈ number_types, state ∈ states
    ]
    for approximation ∈ (PNApproximation(0), PNApproximation(7//2), PNApproximation())
        for Scheme ∈ (TaylorT1, TaylorT4, TaylorT5)
            @test isempty(check_scheme(Scheme(approximation), samples...))
        end
    end
end
