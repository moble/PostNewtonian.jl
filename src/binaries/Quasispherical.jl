# `Quasispherical`, the state of a binary on a noneccentric orbit whose spins may precess.

"""
    Quasispherical{T} <: BinaryState{14,T}
    Quasispherical(M₁, M₂, χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ, Rʷ, Rˣ, Rʸ, Rᶻ, v, Φ)
    Quasispherical(; M₁, M₂, χ⃗₁=(0, 0, 0), χ⃗₂=(0, 0, 0), R=1, v, Φ=0)

The state of a binary on a noneccentric orbit whose spins may point in any direction, so
that the spins and the orbital plane precess.

It stores the masses [`M₁`](@ref) and [`M₂`](@ref), the components of the spins
[`χ⃗₁`](@ref) and [`χ⃗₂`](@ref) in the inertial frame, the components of the frame rotor
[`R`](@ref), the frequency parameter [`v`](@ref), and the phase [`Φ`](@ref), fourteen
numbers in the order of the state with precessing spins in earlier versions of this package.
The components are the quantities `χ₁ˣ` to `χ₂ᶻ` and `Rʷ` to `Rᶻ` of `PNVariables`, which
are not public.  The rotor is normalized when it is read, so the stored components may
drift from a unit norm in an evolution without harm.  `Φ` is stored apart from the rotor,
so that the phase is counted without being wrapped.  The formulas of the vectors and of the
rotor are in [`QuasisphericalVariables`](@ref PostNewtonian.QuasisphericalVariables).

The keywords are accepted in either spelling, as in `Quasispherical(; M1=0.6, M2=0.4,
chi1=(0.1, 0.2, 0.3), v=0.25)`.  A spin may be a `QuatVec` of Quaternionic, a vector, or a
tuple of three numbers, and any other number of components raises an `ArgumentError`.  `R`
may be anything from which `Quaternion` makes a quaternion, with the identity, `R=1`, as
the default, and it is normalized; a tuple, or a quaternion that is zero or not finite,
raises an `ArgumentError`.  The numbers are converted to one floating-point type, as for
[`Quasicircular`](@ref PostNewtonian.Quasicircular), and the default rotor does not change
that type.
"""
struct Quasispherical{T} <: BinaryState{14,T}
    M₁::T
    M₂::T
    χ₁ˣ::T
    χ₁ʸ::T
    χ₁ᶻ::T
    χ₂ˣ::T
    χ₂ʸ::T
    χ₂ᶻ::T
    Rʷ::T
    Rˣ::T
    Rʸ::T
    Rᶻ::T
    v::T
    Φ::T
end

@ascii_keywords function Quasispherical(; M₁, M₂, χ⃗₁=(0, 0, 0), χ⃗₂=(0, 0, 0), R=1, v, Φ=0)
    χ⃗₁, χ⃗₂, R = spin_vector(:χ⃗₁, χ⃗₁), spin_vector(:χ⃗₂, χ⃗₂), frame_quaternion(R)
    T = float(promote_type(map(numbertype, (M₁, M₂, χ⃗₁, χ⃗₂, R, v, Φ))...))
    # The rotor is normalized in `T`, so that the default `R=1` doesn't widen `Float32`.
    R = Rotor(Quaternion{T}(R))
    return Quasispherical{T}(
        M₁, M₂, χ⃗₁.x, χ⃗₁.y, χ⃗₁.z, χ⃗₂.x, χ⃗₂.y, χ⃗₂.z, R.w, R.x, R.y, R.z, v, Φ
    )
end

# A spin given to the keyword constructor: a `QuatVec` as it is, or exactly three numbers.
spin_vector(::Symbol, χ⃗::QuatVec) = χ⃗
function spin_vector(keyword::Symbol, χ⃗)
    length(χ⃗) == 3 || throw(
        ArgumentError(
            "\nA spin is given as a vector, by exactly three components in\n" *
            "the inertial frame.  A component along `ℓ̂` alone is given\n" *
            "as `χ₁ˡ` or `χ₂ˡ`.\n" *
            "Keyword: `$keyword`\n" *
            "Got `$χ⃗`.\n" *
            "See the docstring of `Quasispherical`.",
        ),
    )
    return QuatVec(χ⃗...)
end

# The frame given to the keyword constructor, as a quaternion that can be normalized.
function frame_quaternion(R)
    applicable(Quaternion, R) || throw(
        ArgumentError(
            "\nThe frame rotor `R` is given as a quaternion, or as a number\n" *
            "or a vector from which `Quaternion` makes one.\n" *
            "Got `$R`.\n" *
            "See the docstring of `Quasispherical`.",
        ),
    )
    quaternion = Quaternion(R)
    isfinite(quaternion) && !iszero(quaternion) || throw(
        ArgumentError(
            "\nThe frame rotor `R` is made by normalizing a quaternion,\n" *
            "which has to be finite and can't be zero.\n" *
            "Got `$R`.\n" *
            "See the docstring of `Quasispherical`.",
        ),
    )
    return quaternion
end

# The rotor `R` becomes `R 𝐤`, whose components are `(-Rᶻ, Rʸ, -Rˣ, Rʷ)`.
function swapped(s::Quasispherical)
    masses = (s.M₂, s.M₁)
    spins = (s.χ₂ˣ, s.χ₂ʸ, s.χ₂ᶻ, s.χ₁ˣ, s.χ₁ʸ, s.χ₁ᶻ)
    rotor = (-s.Rᶻ, s.Rʸ, -s.Rˣ, s.Rʷ)
    return Quasispherical(masses..., spins..., rotor..., s.v, s.Φ + π)
end

# The rates of the assembled quantities, as rates of the stored numbers.  The stored
# quaternion `q` may drift from a unit norm, and `R = q / |q|`, so the rate of `q` that
# turns `R` at the given rate is `|q|` times the rate of `R`.
function stored_rates(binary::Binary{<:Quasispherical}, pair::Pair{typeof(χ⃗₁)})
    χ̇ = pair.second
    return (PNVariables.χ₁ˣ => χ̇.x, PNVariables.χ₁ʸ => χ̇.y, PNVariables.χ₁ᶻ => χ̇.z)
end
function stored_rates(binary::Binary{<:Quasispherical}, pair::Pair{typeof(χ⃗₂)})
    χ̇ = pair.second
    return (PNVariables.χ₂ˣ => χ̇.x, PNVariables.χ₂ʸ => χ̇.y, PNVariables.χ₂ᶻ => χ̇.z)
end
function stored_rates(binary::Binary{<:Quasispherical}, pair::Pair{typeof(R)})
    (; Rʷ, Rˣ, Rʸ, Rᶻ) = binary.state
    q̇ = hypot(Rʷ, Rˣ, Rʸ, Rᶻ) * pair.second
    return (
        PNVariables.Rʷ => q̇.w,
        PNVariables.Rˣ => q̇.x,
        PNVariables.Rʸ => q̇.y,
        PNVariables.Rᶻ => q̇.z,
    )
end

spin_trait(::Type{<:Quasispherical}) = GenericSpins
orbit_trait(::Type{<:Quasispherical}) = NoneccentricOrbit

"""
    QuasisphericalVariables

The formula module of [`Quasispherical`](@ref PostNewtonian.Quasispherical), with a formula
for each variable that the traits of that state require and that it does not store.

The spins are `χ⃗₁ = χ₁ˣ 𝐢 + χ₁ʸ 𝐣 + χ₁ᶻ 𝐤` and `χ⃗₂` likewise, and the rotor is the
normalized `Rʷ + Rˣ 𝐢 + Rʸ 𝐣 + Rᶻ 𝐤`.
"""
@formulas module QuasisphericalVariables
import PostNewtonian: Quasispherical, R, χ⃗₁, χ⃗₂
import PostNewtonian.PNVariables: χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ, Rʷ, Rˣ, Rʸ, Rᶻ
import Quaternionic: QuatVec, Rotor

iscompatible(binary, approximation) = true

@variable R(binary::Binary{<:Quasispherical}) = Rotor(Rʷ, Rˣ, Rʸ, Rᶻ)
@variable χ⃗₁(binary::Binary{<:Quasispherical}) = QuatVec(χ₁ˣ, χ₁ʸ, χ₁ᶻ)
@variable χ⃗₂(binary::Binary{<:Quasispherical}) = QuatVec(χ₂ˣ, χ₂ʸ, χ₂ᶻ)

end

@testitem "Quasispherical supplies what its traits require" begin
    # `check_state` checks the contract of a state type on a sample made from a random
    # binary: its traits are constants when the code is compiled, every variable that its
    # traits require evaluates without allocating and with a type that the compiler
    # infers, its fields are quantities of the vocabulary, and it survives a change of
    # number type to `Float32` and to `BigFloat`.  An empty list means that
    # `Quasispherical` upholds the contract, and otherwise each problem is described in a
    # sentence of the list.
    using PostNewtonian: check_state, Quasispherical

    @test isempty(check_state(Quasispherical))
end
