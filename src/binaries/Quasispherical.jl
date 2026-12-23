# `Quasispherical`, the state of a binary on a noneccentric orbit whose spins may precess.

"""
    Quasispherical{T} <: BinaryState{14,T}
    Quasispherical(M₁, M₂, χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ, Rʷ, Rˣ, Rʸ, Rᶻ, v, Φ)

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
