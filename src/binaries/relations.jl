# Functions that make one binary from another, even if it involves projection and may be
# lossy.

# A state of any type, made from the values of its stored quantities on any binary, as in
# `Quasispherical(binary)` for a quasicircular `binary`.
function (::Type{S})(binary::Binary) where {S<:BinaryState}
    quantities = stored_quantities(S)
    if any(isnothing, quantities)
        field = fieldname(S, findfirst(isnothing, quantities))
        throw(
            ArgumentError(
                "\nA state is made from a binary by evaluating the quantity\n" *
                "that each field stores, but this field does not store a\n" *
                "quantity of the state's vocabulary.\n" *
                "Field: `$field`\n" *
                "State: `$S`\n" *
                "See the docstring of `BinaryState`.",
            ),
        )
    end
    return S(map(q -> q(binary), quantities)...)
end

"""
    aligned(binary)

The binary with only the components of the spins along `ℓ̂`.

This is the mapping by which a formula for aligned spins is applied to a binary whose spins
precess — for example, as `ℱ(aligned(binary))` inside another formula.  The result has a
frame of its own, with `ℓ̂` along `ẑ`, so it is for formulas whose values do not depend on
the frame: scalars, and modes in the co-orbital frame.

The method depends on the trait of the orbit.  A binary on a noneccentric orbit becomes a
[`Quasicircular`](@ref) binary with the same parameters, masses, `v`, and `Φ`, and with the
components [`χ₁ˡ`](@ref) and [`χ₂ˡ`](@ref) of its spins along `ℓ̂`.  The frame of the result
is turned about `ẑ` by `Φ`.  The projection of an eccentric binary is not written yet, so it
raises a `MethodError` rather than dropping the eccentricity.
"""
function aligned end
aligned(binary::Binary) = aligned(binary, orbit_trait(binary))

"""
    swapped(binary)

Return the same binary with the labels of the two bodies exchanged.

For example, the vector `n̂` points from one body to the other, so it is reversed.  This is
useful for defining a quantity on body 2 from the same formula on body 1, wherever we don't
want to re-implement it explicitly.

The masses, the spins, and the bodies are exchanged, and the frame is turned by π about
`ℓ̂`, so `n̂` and `λ̂` are reversed and `ℓ̂` is kept: the rotor `R` becomes `R 𝐤`, and the
phase `Φ` becomes `Φ + π`.  Each state type gives its own method, since only a state's file
refers to its fields.  Swapping twice gives the same binary physically, but with the phase
`Φ + 2π` and the rotor `-R`, so the result is not `==` to the original.
"""
function swapped end
swapped(binary::Binary) = Binary(swapped(binary.state), swapped(binary.parameters))
swapped(parameters::NoParameters) = parameters

"""
    with(binary; values...)
    with(approximation; parts...)

A copy of a binary with some of its stored values changed, as in `with(binary; v=0.3)`, or a
copy of an approximation with some of its parts changed, as in `with(approximation;
coordinates=ADM())`.  The second form is not written yet.

Each name may be given in either spelling, as in `with(binary; Phi=0)`.  Only a value that
the state stores can be changed, so the spins of a quasispherical state, which stores their
components, are changed as in `with(binary; χ₁ˣ=0.1)`.  The number type of the result is
the promotion of the binary's and of the new values', so `with(binary; v=big(3)/10)` is a
binary of `BigFloat`.  The parameters are kept, and [`map_numbers`](@ref) converts each of
their numbers to the promotion of that type and its own.  A star of `BigFloat` beside a
state of `Float64` therefore keeps its digits.
"""
function with end

function with(binary::Binary; changes...)
    state = binary.state
    S = typeof(state)
    names = map(unicode_name, keys(changes))
    allunique(names) || throw(
        ArgumentError(
            "\nA stored value was given twice, once in each spelling.\n" *
            "Got `$(join(keys(changes), ", "))`.\n" *
            "See the docstring of `with`.",
        ),
    )
    given = NamedTuple{names}(values(values(changes)))
    for name ∈ names
        hasfield(S, name) || throw(
            ArgumentError(
                "\nOnly a value that the state stores can be changed, and this\n" *
                "one is not stored.\n" *
                "Got `$name`.\n" *
                "Fields: `$(join(fieldnames(S), ", "))`\n" *
                "See the docstring of `with`.",
            ),
        )
    end
    T = promote_type(numbertype(state), map(numbertype, values(given))...)
    fields = map(
        name -> haskey(given, name) ? given[name] : getfield(state, name), fieldnames(S)
    )
    # A number of the parameters may have a wider type than `T`, which it keeps.
    promoted(x) = convert(promote_type(T, typeof(x)), x)
    parameters = map_numbers(promoted, binary.parameters)
    return Binary(StaticArrays.similar_type(S, T)(fields...), parameters)
end

"""
    solved(binary, q => value, approximation; varying)

The binary in which the quantity `q`, which is not stored, has the given value, reached by
varying the one stored variable `varying`.

This inverts a formula, as in `solved(binary, γₚₙ => 0.04, approximation; varying=v)`.  It
raises an error if the iteration does not converge.
"""
function solved end
