# A `Binary`, composed of a `BinaryState` and a `BinaryParameters`.  A `Binary` is just
# meant to encapsulate a set of numbers, their names, and the basic rules about whether they
# evolve (putting them in `BinaryState`) or not (putting them in `BinaryParameters`).  It is
# *not* meant to encode how those numbers are interpreted physically; those are features of
# the `Scheme`.

"""
    BinaryState{N,T} <: FieldVector{N,T}

The part of a binary that evolves: `N` numbers of type `T`, each in a separate field.

The elements of a `BinaryState` can be accessed by the name of the field in the struct, or
just as if the struct were a vector.

A state is a subtype of `StaticArray`, so it can also be passed directly to an ODE solver,
optimizer, etc.  A 3-vector or a quaternion should be stored as components.  A state by
itself can stand for a binary with no parameters; see [`Binary`](@ref).

The number type `T` is the last parameter of a state type, as in `MyState{T}`.  A change of
number type, as in `map(big, state)` or in the dual numbers of a derivative, then gives a
state of the same type with the new number type, where StaticArrays alone would give a plain
`SVector`.

A state of any type can be made from a binary, as in `Quasispherical(binary)`, by
evaluating on the binary the quantity that each field stores, as
[`stored_quantities`](@ref) gives them.  A binary with aligned spins can be described in
this way by a state whose spins may precess, and a state of `Float64` becomes one of
`BigFloat` with `Quasicircular{BigFloat}(binary)`.

A new state type supplies four things.

  - Fields, preferably named after quantities of the shared vocabulary from the module
    `PNVariables`.
  - Its traits — methods of [`spin_trait`](@ref) and [`orbit_trait`](@ref).  A state type
    that doesn't declare any trait defaults to the most inclusive one.
  - A formula for each variable that its traits require and it does not store, which
    [`required_variables`](@ref) lists.
  - A test item beside its definition that calls [`check_state`](@ref).
"""
abstract type BinaryState{N,T} <: FieldVector{N,T} end

# A state of another number type has the same type, with the new number type as its last
# parameter; in every other case, the answer is StaticArrays'.
function StaticArrays.similar_type(
    ::Type{S}, ::Type{T}, size::Size
) where {S<:BinaryState,T}
    size === Size(S) || return StaticArrays.similar_type(SArray, T, size)
    parameters = S isa DataType ? Tuple(S.parameters) : ()
    if !isempty(parameters) && last(parameters) === eltype(S)
        return Base.typename(S).wrapper{Base.front(parameters)...,T}
    end
    return T === eltype(S) ? S : StaticArrays.similar_type(SArray, T, size)
end

"""
    BinaryParameters

The part of a binary that does not evolve, such as the two body types, or tidal
deformability coefficients.

A subtype stores whatever a quantity may read that the state does not hold.  One kind of
order belongs here.  Where the variables of a state are themselves defined by a series, as
the averaged variables of a near-identity transformation are, the order of that series is
part of what the numbers mean, and the parameters record it.  The order at which a formula
is truncated is another thing, and belongs to an [`Approximation`](@ref).

A subtype that stores numbers has a method of [`map_numbers`](@ref), so that the number type
of a whole binary can be changed.
"""
abstract type BinaryParameters end

"""
    NoParameters()

The parameters of a binary of which only the state is known.

A quantity whose value follows from the state alone can be evaluated on such a binary, and
one that reads a body raises [`MissingVariable`](@ref).
"""
struct NoParameters <: BinaryParameters end

"""
    map_numbers(f, parameters)
    map_numbers(f, body)

The parameters of a binary, or one body in them, with the function `f` applied to each
number that they store.

When the number type of a state changes, as in [`with`](@ref), the parameters of its binary
are converted by this function.  There, `f` promotes each number to the new type, so a
number of a wider type keeps its own.  By default the argument is returned unchanged, which
is right for whatever doesn't store numbers, such as [`NoParameters`](@ref) or a
[`BlackHole`](@ref).  A type of your own that stores numbers needs a method, such as this
one for parameters `Masses` that store `M₁` and `M₂`:

```julia
PostNewtonian.map_numbers(f, masses::Masses) = Masses(f(masses.M₁), f(masses.M₂))
```

Without that method, its numbers keep their own type, so a formula on a binary of `BigFloat`
is only as accurate as they are.
"""
map_numbers(f, x) = x

"""
    Binary(state, parameters)
    Binary(state)

A binary, composed of a [`BinaryState`](@ref), which evolves, and a
[`BinaryParameters`](@ref), which does not.

A binary is a set of numbers and their names.  It records neither the order at which a
formula is truncated nor the conventions in which its numbers are read; those belong to an
[`Approximation`](@ref), which a [`Scheme`](@ref) holds.  With a state alone, the parameters
are [`NoParameters`](@ref).

`map(f, binary)` applies `f` to every number of the binary, in its state and, by
[`map_numbers`](@ref), in its parameters, so `map(big, binary)` is the same binary in
`BigFloat`.
"""
struct Binary{S<:BinaryState,P<:BinaryParameters}
    state::S
    parameters::P
end

Binary(state::BinaryState) = Binary(state, NoParameters())

function Base.map(f, binary::Binary)
    return Binary(map(f, binary.state), map_numbers(f, binary.parameters))
end

# The number type of a binary is that of its state.
numbertype(::Type{<:Binary{S}}) where {S} = numbertype(S)
