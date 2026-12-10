# The bodies, and the parameters made of two of them.

"""
    BlackHole()

A black hole, as a body of a binary.  It does not have any fields, because a black hole is
described by its mass and its spin, which the state stores.
"""
struct BlackHole end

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
