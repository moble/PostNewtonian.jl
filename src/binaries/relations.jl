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
"""
function aligned end

"""
    swapped(binary)

Return the same binary with the labels of the two bodies exchanged.

For example, the vector `n̂` points from one body to the other, so it is reversed.  This is
useful for defining a quantity on body 2 from the same formula on body 1, wherever we don't
want to re-implement it explicitly.
"""
function swapped end

"""
    with(binary; values...)
    with(approximation; parts...)

A copy of a binary with some of its stored values changed, as in `with(binary; v=0.3)`, or a
copy of an approximation with some of its parts changed, as in `with(approximation;
coordinates=ADM())`.
"""
function with end

"""
    solved(binary, q => value, approximation; varying)

The binary in which the quantity `q`, which is not stored, has the given value, reached by
varying the one stored variable `varying`.

This inverts a formula, as in `solved(binary, γₚₙ => 0.04, approximation; varying=v)`.  It
raises an error if the iteration does not converge.
"""
function solved end
