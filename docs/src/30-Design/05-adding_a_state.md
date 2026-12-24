```@meta
CurrentModule = PostNewtonian
```

# Adding a kind of state

A kind of state is a subtype of [`BinaryState`](@ref) that stores a
different set of numbers, such as the components of precessing spins,
or the elements of an eccentric orbit.  This page shows what a new
state type supplies, using
[`Quasispherical`](@ref PostNewtonian.Quasispherical) as the example,
and how its contract is checked.  Its file is
`src/binaries/Quasispherical.jl`.

## The four things a state supplies

**Fields named after quantities of the vocabulary.**  Each field is
read by formulas as the quantity of [`PNVariables`](@ref
PostNewtonian.PNVariables) with the same name, under its first name,
so `Φ` and not `Phi`.  The state type has the number type as its last
parameter, so that a change of number type, as in
`map(BigFloat, state)`, keeps the kind of state.

```julia
struct Quasispherical{T} <: BinaryState{14,T}
    M₁::T
    M₂::T
    χ₁ˣ::T
    ⋮
    Rᶻ::T
    v::T
    Φ::T
end
```

A field whose quantity the vocabulary doesn't have yet needs a
declaration there first, as the components `χ₁ˣ` to `χ₂ᶻ` and `Rʷ` to
`Rᶻ` were declared for this state, with their dimensions.  The
function [`stored_quantities`](@ref PostNewtonian.stored_quantities)
gives the quantity of each field, and the absolute tolerances of an
evolution come from their dimensions.

**Its trait on each axis.**  Which binaries the state can describe is
given by its spin trait and its orbit trait, and every predicate, such
as `isspinaligned`, follows from them:

```julia
spin_trait(::Type{<:Quasispherical}) = GenericSpins
orbit_trait(::Type{<:Quasispherical}) = NoneccentricOrbit
```

**A formula for each variable that its traits require and that it
doesn't store.**  [`required_variables`](@ref) lists them for each
trait.  They are written in a formula module of the state's own,
beside its definition:

```julia
@formulas module QuasisphericalVariables
import PostNewtonian: Quasispherical, R, χ⃗₁, χ⃗₂
import PostNewtonian.PNVariables: χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ
import PostNewtonian.PNVariables: Rʷ, Rˣ, Rʸ, Rᶻ
import Quaternionic: QuatVec, Rotor

iscompatible(binary, approximation) = true

@variable R(binary::Binary{<:Quasispherical}) = Rotor(Rʷ, Rˣ, Rʸ, Rᶻ)
@variable χ⃗₁(binary::Binary{<:Quasispherical}) =
    QuatVec(χ₁ˣ, χ₁ʸ, χ₁ᶻ)
@variable χ⃗₂(binary::Binary{<:Quasispherical}) =
    QuatVec(χ₂ˣ, χ₂ʸ, χ₂ᶻ)

end
```

**A test item beside the definition that calls `check_state`.**  It is
described in the last section of this page.

## A keyword constructor and `swapped`

A state is also made from keywords, which [`BinaryState`](@ref) with
keywords calls when it chooses this state.  The macro
[`@ascii_keywords`](@ref PostNewtonian.@ascii_keywords) lets each
keyword be given in its ASCII spelling as well, as in `chi1` for
`χ⃗₁`:

```julia
@ascii_keywords function Quasispherical(;
    M₁, M₂, χ⃗₁=(0, 0, 0), χ⃗₂=(0, 0, 0), R=1, v, Φ=0
)
    ⋮
end
```

[`swapped`](@ref) exchanges the labels of the bodies, and it has a
method for each state type in the state's own file, since only that
file refers to the state's fields.  The masses and the spins are
exchanged, and the frame turns by half a turn about `ℓ̂`, so that
`n̂`, which points from body 2 to body 1, is reversed.  For this state
the rotor `R` becomes `R 𝐤`, and the phase grows by `π`.  A test in
`test/binaries/swapped.jl` checks every quantity of the package
against a table of how it changes, on a few sample binaries, so a new
state type needs a sample binary of its own added there.

## The contract

[`check_state`](@ref) checks that a state type upholds the contract of
a `BinaryState`.  It first checks that every field is a quantity of
the state's vocabulary, under its first name.  `check_state(S)` then
makes a sample state from a random binary, `S(rand(Xoshiro(1), BBH))`,
by evaluating on that binary the quantity that each field stores.  On
that sample, it checks that the traits and the predicates are
constants when the code is compiled, that every required variable
evaluates with a type that the compiler infers, that the state
survives a change of number type to `Float32` and to `BigFloat` with
its variables in the new type, and that a state of `Float64` is
`isbits` and its variables are evaluated without allocating.  Each
problem is a sentence of the list that it returns, so the test item
beside the definition is

```jldoctest
julia> using PostNewtonian: check_state, Quasispherical

julia> isempty(check_state(Quasispherical))
true
```

A state whose quantities a random binary doesn't determine, such as
an eccentric one, is checked on a sample that it is given, as
`check_state(state)`, where `state` is a state of `Float64`.

A state type is not yet a state that can be evolved.  An evolution
needs a tangent of a scheme for the state, which is described on the
page [Adding a scheme](@ref).  A tangent may name a quantity that the
state assembles from its stored numbers, as `Quasispherical` assembles
`χ⃗₁`, `χ⃗₂`, and `R`.  For each of those, the file of the state needs
a method of [`stored_rates`](@ref), which gives the rates of the
stored numbers.
