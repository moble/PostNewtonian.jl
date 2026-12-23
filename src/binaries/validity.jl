# The conditions that any binary must satisfy, whatever the scheme: positive masses, and
# spins below 1.

"""
    validity(binary)

A `NamedTuple` of numbers that are positive while `binary` is physically valid.

These are used by `Scheme`s with [`termination`](@ref) to determine whether the evolution
should stop.  The default method just returns the masses `M₁` and `M₂`, and `χ₁deficit` and
`χ₂deficit`, which are `1 - |χ⃗₁|²` and `1 - |χ⃗₂|²`.  Note that we use the *squares* of the
magnitudes of the spins, rather than just the magnitude, because the derivative of the
magnitude is infinite where the spin is zero, and a dual number would then have a derivative
that is not a number.
"""
function validity(binary)
    return (
        M₁=M₁(binary),
        M₂=M₂(binary),
        χ₁deficit=1 - abs2(χ⃗₁(binary)),
        χ₂deficit=1 - abs2(χ⃗₂(binary)),
    )
end
