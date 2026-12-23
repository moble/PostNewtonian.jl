# The bodies, and the parameters made of two of them.

"""
    BlackHole()

A black hole, as a body of a binary.  It does not have any fields, because a black hole is
described by its mass and its spin, which the state stores.

The parameters by which a body differs from a point mass have fixed values for a black hole:
the constants of the quadrupole and of the octupole that its spin induces are `κ = λ = 1`,
and its tidal deformability is `Λ = 0`.  The constant `κ` is defined in Eq. (21) of
[AbacEtAl2025](@cite), which cites [Thorne1980](@citet) for the value 1 of a black hole, and
[Marsat2014](@citet) chooses the numerical factors of `κ` and `λ` so that both are 1 for a
black hole.
"""
struct BlackHole end

"""
    NeutronStar(Λ, κ, λ)
    NeutronStar(; Λ, κ, λ)

A neutron star, as a body of a binary, which stores the parameters by which it differs from
a point mass and which do not evolve.

`Λ` is the dimensionless tidal deformability, as in Eq. (18) of [AbacEtAl2025](@cite), and
`κ` and `λ` are the constants of the quadrupole and of the octupole that the spin of the
star induces, as in Eq. (21) of the same paper and Eq. (4.11) of [Marsat2014](@citet),
respectively; they are what [`Λ₁`](@ref), [`κ₁`](@ref), and [`λ₁`](@ref) give for
body 1.  All three are required, since their values depend on the equation of state of the
star.  The three are converted to one number type, and the keywords are accepted in either
spelling, as in `NeutronStar(; Lambda=400, kappa=6, lambda=12)`.

The binding energy [`ℰ`](@ref) and the flux [`ℱ`](@ref) depend on `Λ` only from 5PN on, in
the terms given by [VinesEtAl2011](@citet), so at 3.5PN, for example, they don't depend on
it.
"""
struct NeutronStar{T}
    Λ::T
    κ::T
    λ::T
end
NeutronStar(Λ, κ, λ) = NeutronStar(promote(Λ, κ, λ)...)
@ascii_keywords NeutronStar(; Λ, κ, λ) = NeutronStar(Λ, κ, λ)
NeutronStar{T}(star::NeutronStar) where {T} = NeutronStar{T}(star.Λ, star.κ, star.λ)

numbertype(::Type{NeutronStar{T}}) where {T} = numbertype(T)

"""
    Bodies(body₁, body₂)

The parameters of a binary that store its two bodies, such as two [`BlackHole`](@ref)s.

The types of the bodies are the parameters `B₁` and `B₂` of the type `Bodies{B₁,B₂}`.  A
body stores whatever describes it and does not evolve, so a black hole does not store
anything.
"""
struct Bodies{B₁,B₂} <: BinaryParameters
    body₁::B₁
    body₂::B₂
end

swapped(bodies::Bodies) = Bodies(bodies.body₂, bodies.body₁)

# A black hole doesn't store numbers, so the default method returns it unchanged.
function map_numbers(f, bodies::Bodies)
    return Bodies(map_numbers(f, bodies.body₁), map_numbers(f, bodies.body₂))
end
map_numbers(f, star::NeutronStar) = NeutronStar(f(star.Λ), f(star.κ), f(star.λ))

body_trait(::Type{Bodies{B₁,B₂}}) where {B₁,B₂} = Tuple{B₁,B₂}
isbinaryblackhole(binary) = body_trait(binary) <: Tuple{BlackHole,BlackHole}

"""
    BBH{S}
    BBH(state)

A binary of two black holes, whose state has the type `S`.  `BBH{S}` is
`Binary{S,Bodies{BlackHole,BlackHole}}`.

`BBH(state)` makes the binary of two black holes with that state, as in
`BBH(Quasicircular(M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ))`.
"""
const BBH{S} = Binary{S,Bodies{BlackHole,BlackHole}}
BBH(state::BinaryState) = BBH{typeof(state)}(state, Bodies(BlackHole(), BlackHole()))

"""
    BHNS{S}
    BHNS(state, star)

A binary of a black hole, body 1, and a [`NeutronStar`](@ref), body 2, whose state has the
type `S`.

`BHNS(state, star)` converts the state and the star to one number type, the promotion of
both, so that the number type of the binary describes every number in it.  The star is
body 2, because the black hole is usually the heavier of the two, and the LIGO, Virgo, and
KAGRA collaborations call the heavier body 1.  A binary made with the labels exchanged, as
by [`swapped`](@ref), is a binary of the same bodies but not a `BHNS`, so a formula tests
the kinds of the bodies with predicates, and not with this type.
"""
const BHNS{S} = Binary{S,<:Bodies{BlackHole,<:NeutronStar}}
function BHNS(state::BinaryState, star::NeutronStar)
    T = promote_type(numbertype(state), numbertype(star))
    return Binary(map(T, state), Bodies(BlackHole(), NeutronStar{T}(star)))
end

"""
    NSNS{S}
    NSNS(state, star₁, star₂)

A binary of two [`NeutronStar`](@ref)s, whose state has the type `S`.

`NSNS(state, star₁, star₂)` converts the state and the stars to one number type, as
[`BHNS`](@ref) does.
"""
const NSNS{S} = Binary{S,<:Bodies{<:NeutronStar,<:NeutronStar}}
function NSNS(state::BinaryState, star₁::NeutronStar, star₂::NeutronStar)
    T = promote_type(numbertype(state), numbertype(star₁), numbertype(star₂))
    return Binary(map(T, state), Bodies(NeutronStar{T}(star₁), NeutronStar{T}(star₂)))
end

"""
    BodyVariables

The formula module of the bodies, which gives each parameter of the bodies, from
[`Λ₁`](@ref) to [`λ₂`](@ref), a formula for a binary whose parameters are
[`Bodies`](@ref).

The formulas read the parameters of each body from its kind: the fixed values of a
[`BlackHole`](@ref), and the stored values of a [`NeutronStar`](@ref).  A new kind of body
adds a method of each of the three functions `Λ`, `κ`, and `λ` of this module, for one
body, rather than six formulas, and a method of [`map_numbers`](@ref) if it stores numbers.
On a binary whose parameters don't store bodies, such as one made from a state alone, each
of the six still raises [`MissingVariable`](@ref) when it is called with an approximation,
and [`MissingApproximation`](@ref) without one.
"""
@formulas module BodyVariables
import PostNewtonian: Bodies, BlackHole, NeutronStar, BinaryState
import PostNewtonian: Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂

iscompatible(binary, approximation) = true

# The parameters of one body, by its kind.
Λ(::BlackHole) = 0
κ(::BlackHole) = 1
λ(::BlackHole) = 1
Λ(star::NeutronStar) = star.Λ
κ(star::NeutronStar) = star.κ
λ(star::NeutronStar) = star.λ

@variable Λ₁(binary::Binary{<:BinaryState,<:Bodies}) = Λ(binary.parameters.body₁)
@variable Λ₂(binary::Binary{<:BinaryState,<:Bodies}) = Λ(binary.parameters.body₂)
@variable κ₁(binary::Binary{<:BinaryState,<:Bodies}) = κ(binary.parameters.body₁)
@variable κ₂(binary::Binary{<:BinaryState,<:Bodies}) = κ(binary.parameters.body₂)
@variable λ₁(binary::Binary{<:BinaryState,<:Bodies}) = λ(binary.parameters.body₁)
@variable λ₂(binary::Binary{<:BinaryState,<:Bodies}) = λ(binary.parameters.body₂)

end
