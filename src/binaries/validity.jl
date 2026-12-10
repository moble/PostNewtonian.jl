# The conditions that any binary must satisfy, whatever the scheme: positive masses, and
# spins below 1.

"""
    validity(binary)

Named numbers, each of which is positive while `binary` is physically valid, whatever the
scheme: `M₁` and `M₂` are the masses, and `χ₁deficit` and `χ₂deficit` are `1 - |χ⃗₁|²` and
`1 - |χ⃗₂|²`, by which the square of the magnitude of each spin falls short of 1.

The [`termination`](@ref) of every scheme includes these, as in
`(; validity(binary)..., v̇)`.  The square of the magnitude of a spin is used, and not the
magnitude itself, because the derivative of the magnitude is infinite where the spin is
zero, and a dual number would then have a derivative that is not a number.
"""
function validity(binary)
    return (
        M₁=M₁(binary),
        M₂=M₂(binary),
        χ₁deficit=1 - abs2(χ⃗₁(binary)),
        χ₂deficit=1 - abs2(χ⃗₂(binary)),
    )
end
