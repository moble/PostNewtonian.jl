# The traits of a state type, `spin_trait` and `orbit_trait`, and the predicates built
# on them.

"""
    GenericSpins

The widest trait of the spins: a state type with this trait may describe spins in any
direction, which may precess.  [`AlignedSpins`](@ref) and [`NoSpins`](@ref) are narrower.
"""
abstract type GenericSpins end

"""
    AlignedSpins <: GenericSpins

The trait of a state type that describes only spins that are zero or along `ℓ̂`, the
direction of the orbital angular velocity.  Such spins never precess.
"""
abstract type AlignedSpins <: GenericSpins end

"""
    NoSpins <: AlignedSpins

The trait of a state type that describes only nonspinning bodies.  Note that this must be
interpreted to mean that tidal heating should not be computed.
"""
abstract type NoSpins <: AlignedSpins end

"""
    AnyOrbit

The widest trait of the orbit: a state type with this trait may describe any orbit, bound or
not.  [`Bound`](@ref) and [`NoneccentricOrbit`](@ref) are narrower.
"""
abstract type AnyOrbit end

"""
    Bound <: AnyOrbit

The trait of a state type that describes only bound orbits, which may be eccentric.
"""
abstract type Bound <: AnyOrbit end

"""
    NoneccentricOrbit <: Bound

The trait of a state type that describes only orbits without eccentricity.  With aligned
spins such an orbit is quasicircular, and with generic spins it precesses and is
quasispherical; see [`isquasicircular`](@ref) and [`isquasispherical`](@ref).
"""
abstract type NoneccentricOrbit <: Bound end

"""
    spin_trait(S)
    spin_trait(binary)

The trait of the spins that the state type `S` describes: [`NoSpins`](@ref),
[`AlignedSpins`](@ref), or [`GenericSpins`](@ref).

A state type should have its trait declared with a method, as in
`spin_trait(::Type{<:MyState}) = AlignedSpins`; the default will be `GenericSpins`.  The
trait says what the type *can* describe, not what its numbers happen to be: a state that
stores three components of each spin has `GenericSpins` even when those components are zero.
The argument may also be a state instance, a [`Binary`](@ref) instance, or the type of one;
these other methods will be defined automatically by the example above.
"""
spin_trait(::Type{<:BinaryState}) = GenericSpins
spin_trait(::Type{<:Binary{S}}) where {S<:BinaryState} = spin_trait(S)
spin_trait(binary::Union{Binary,BinaryState}) = spin_trait(typeof(binary))

"""
    orbit_trait(S)
    orbit_trait(binary)

The trait of the orbits that the state type `S` describes: [`NoneccentricOrbit`](@ref),
[`Bound`](@ref), or [`AnyOrbit`](@ref).

A state type should have its trait declared with a method, as in
`orbit_trait(::Type{<:MyState}) = NoneccentricOrbit`; the default will be `AnyOrbit`.  The
trait says what the type *can* describe, not what its numbers happen to be: a state that
stores an eccentricity has `AnyOrbit` even when that eccentricity is zero.  The argument may
also be a state instance, a [`Binary`](@ref) instance, or the type of one; these other
methods will be defined automatically by the example above.
"""
orbit_trait(::Type{<:BinaryState}) = AnyOrbit
orbit_trait(::Type{<:Binary{S}}) where {S<:BinaryState} = orbit_trait(S)
orbit_trait(binary::Union{Binary,BinaryState}) = orbit_trait(typeof(binary))

"""
    isnonspinning(binary)

Whether the state type of `binary` describes only nonspinning bodies.

This and the other predicates take whatever [`spin_trait`](@ref) takes.  Each follows from
the two traits alone, so its value is known when the code is compiled.
"""
isnonspinning(binary) = spin_trait(binary) <: NoSpins

"""
    isspinaligned(binary)

Whether the state type of `binary` describes only spins that are zero or along `ℓ̂`, which
never precess.
"""
isspinaligned(binary) = spin_trait(binary) <: AlignedSpins

"""
    isnoneccentric(binary)

Whether the state type of `binary` describes only orbits with no eccentricity.
"""
isnoneccentric(binary) = orbit_trait(binary) <: NoneccentricOrbit

"""
    isbound(binary)

Whether the state type of `binary` describes only bound orbits.
"""
isbound(binary) = orbit_trait(binary) <: Bound

"""
    isquasicircular(binary)

Whether the state type of `binary` describes only noneccentric orbits with aligned spins:
`isnoneccentric(binary) && isspinaligned(binary)`.
"""
isquasicircular(binary) = isnoneccentric(binary) && isspinaligned(binary)

"""
    isquasispherical(binary)

Whether the state type of `binary` describes only noneccentric orbits, whatever the spins.
This is the same as [`isnoneccentric`](@ref), so it is true of a quasicircular binary as
well.
"""
isquasispherical(binary) = isnoneccentric(binary)

"""
    iseccentric(binary)

Whether the state type of `binary` allows an eccentric orbit: `!isnoneccentric(binary)`.

This predicate and [`iseccentricnonprecessing`](@ref) say what a state type allows, where
the others say what it guarantees.  They are for choosing defaults, rather than the domain
of a formula.
"""
iseccentric(binary) = !isnoneccentric(binary)

"""
    iseccentricnonprecessing(binary)

Whether the state type of `binary` allows an eccentric orbit and describes only aligned
spins: `iseccentric(binary) && isspinaligned(binary)`.
"""
iseccentricnonprecessing(binary) = iseccentric(binary) && isspinaligned(binary)

"""
    body_trait(binary)
    body_trait(P)

The kinds of the two bodies of a binary, as the type `Tuple{B₁,B₂}` of the types of body 1
and body 2, such as `Tuple{BlackHole,BlackHole}`.

It is a trait of the parameters, of type `P`, because a state by itself doesn't store
information about the bodies.  Parameters that don't store bodies, such as
[`NoParameters`](@ref), give `Tuple{Any,Any}`.  Parameters that store bodies declare their
kinds with a method, as in
`body_trait(::Type{MyBodies{B₁,B₂}}) where {B₁,B₂} = Tuple{B₁,B₂}`.  The argument may
also be a [`Binary`](@ref) instance or its type.
"""
body_trait(::Type{<:BinaryParameters}) = Tuple{Any,Any}
body_trait(::Type{<:Binary{S,P}}) where {S,P} = body_trait(P)
body_trait(binary::Binary) = body_trait(typeof(binary))

"""
    isbinaryblackhole(binary)

Whether both bodies of `binary` are black holes, which is true when
[`body_trait`](@ref)`(binary)` is a subtype of `Tuple{BlackHole,BlackHole}`.

Its value is known from the type of the binary when the code is compiled, so it may be part
of the domain of a formula module.  A binary that doesn't store its bodies, such as one
made from a state alone, is not a binary black hole, because its bodies are not known.
"""
function isbinaryblackhole end

# The predicates of the traits, which `check_state` checks.  The last two are not imported
# by formula modules, because they are for choosing defaults rather than domains.
const PREDICATES = (
    isnonspinning,
    isspinaligned,
    isnoneccentric,
    isbound,
    isquasicircular,
    isquasispherical,
    iseccentric,
    iseccentricnonprecessing,
)

# Whether the value of `f(x...)` is known from the types of `x...` when the code is
# compiled, as a trait or a domain must be.
function isconstant(f, types...)
    return isconcretetype(Core.Compiler.return_type(Val ∘ f, Tuple{types...}))
end
