# `Quasicircular`, the state of a binary on a quasicircular orbit whose spins are along
# `ℓ̂`.

"""
    Quasicircular{T} <: BinaryState{6,T}
    Quasicircular(M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)
    Quasicircular(; M₁, M₂, χ₁ˡ=0, χ₂ˡ=0, v, Φ=0)

The state of a binary on a quasicircular orbit whose spins are along the orbital angular
velocity.

It stores the masses [`M₁`](@ref) and [`M₂`](@ref), the components [`χ₁ˡ`](@ref) and
[`χ₂ˡ`](@ref) of the spins along [`ℓ̂`](@ref), the frequency parameter [`v`](@ref), and the
phase [`Φ`](@ref).  Spins along `ℓ̂` never precess, so `ℓ̂` stays along `ẑ`, and the frame
of the binary turns about `ẑ` by the angle `Φ`.  The formulas of the variables that it does
not store are in [`QuasicircularVariables`](@ref PostNewtonian.QuasicircularVariables).

The keywords are accepted in either spelling, as in `Quasicircular(; M1=0.6, M2=0.4,
v=0.25)`, and the numbers are converted to one floating-point type, so that integers and
rationals give a state of `Float64`, while a `BigFloat` or a dual number is kept.
"""
struct Quasicircular{T} <: BinaryState{6,T}
    M₁::T
    M₂::T
    χ₁ˡ::T
    χ₂ˡ::T
    v::T
    Φ::T
end

@ascii_keywords function Quasicircular(; M₁, M₂, χ₁ˡ=0, χ₂ˡ=0, v, Φ=0)
    T = float(promote_type(map(numbertype, (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ))...))
    return Quasicircular{T}(M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)
end

# The rotor `exp(Φ 𝐤 / 2)` becomes `R 𝐤` when `Φ` becomes `Φ + π`.
function swapped(state::Quasicircular)
    return Quasicircular(state.M₂, state.M₁, state.χ₂ˡ, state.χ₁ˡ, state.v, state.Φ + π)
end

# `Quasicircular` is the aligned state of every noneccentric orbit.
function aligned(binary::Binary, ::Type{<:NoneccentricOrbit})
    return Binary(Quasicircular(binary), binary.parameters)
end

spin_trait(::Type{<:Quasicircular}) = AlignedSpins
orbit_trait(::Type{<:Quasicircular}) = NoneccentricOrbit

"""
    QuasicircularVariables

The formula module of [`Quasicircular`](@ref PostNewtonian.Quasicircular), with a formula
for each variable that the traits of that state require and that it does not store.

The rotor is `R = exp(Φ 𝐤 / 2)`, where `𝐤` is the unit quaternion along `ẑ`, so the frame
is turned about `ẑ` by the angle `Φ`, and the spins are `χ⃗₁ = χ₁ˡ ℓ̂` and `χ⃗₂ = χ₂ˡ ℓ̂`.
The module also gives `ℓ̂ = ẑ` directly, which is exact for this state and does not evaluate
`R`.
"""
@formulas module QuasicircularVariables
import PostNewtonian: Quasicircular, R, χ⃗₁, χ⃗₂, Φ, χ₁ˡ, χ₂ˡ, ℓ̂
import Quaternionic: 𝐤

iscompatible(binary, approximation) = true

@variable R(binary::Binary{<:Quasicircular}) = exp(Φ / 2 * 𝐤)
# The orbit of this state does not precess, so `ℓ̂` is ẑ, in the number type of the state.
@variable ℓ̂(binary::Binary{<:Quasicircular}) = Base.one(Φ) * 𝐤
@variable χ⃗₁(binary::Binary{<:Quasicircular}) = χ₁ˡ * ℓ̂
@variable χ⃗₂(binary::Binary{<:Quasicircular}) = χ₂ˡ * ℓ̂

end

@testitem "Quasicircular supplies what its traits require" begin
    # `check_state` checks the contract of a state type: its traits are constants when the
    # code is compiled, every variable that its traits require evaluates without allocating
    # and with a type that the compiler infers, its fields are quantities of the vocabulary,
    # and it survives a change of number type.  An empty list means that
    # `Quasicircular` upholds the contract, and otherwise each problem is described in a
    # sentence of the list.
    using PostNewtonian: check_state

    @test isempty(check_state(Quasicircular))
end
