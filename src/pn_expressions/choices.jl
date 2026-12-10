# The package's default for each symbol that a paper leaves open, and the constructor of an
# approximation that starts from those defaults.

import PostNewtonian: PNApproximation, KeepIncomplete, Quantity

# Each default is a pair of a quantity and its value, which is a number or the quantity of
# another paper's module.  The gauge constant `r₀′` does not have a default yet.
const DEFAULTS = ()

"""
    PNApproximation(orders=(;), replacements...;
        coordinates=Harmonic(), spin_variables=ConservedNormCovariant(),
        incomplete=KeepIncomplete())

The [`PNApproximation`](@ref) for everyday use, in which whatever is left out takes the
package's default.

  - `orders` is one PN order, which becomes the order named `default`, or a named tuple of
    orders by name, as in `(default=7//2, waveform=3)`.  `PNApproximation()` keeps every
    known term of every quantity, and so does an approximation whose first argument is a
    replacement, as in `PNApproximation(r₀′ => 2)`.
  - Each replacement is a pair that gives a quantity a value, as in `r₀′ => 2`, in place of
    its formula or where it does not have one.  The key is the quantity itself.  The
    approximation starts from the package's default for each symbol that a paper leaves
    open, and a replacement given here takes the place of the default for the same
    quantity.  The package does not have any defaults yet, so a symbol that a paper leaves
    open, such as the gauge constant [`r₀′`](@ref PostNewtonian.r₀′), has to be given here
    wherever a formula needs it.
  - `coordinates`, `spin_variables`, and `incomplete` are the conventions in which the
    numbers of a binary are read and the rule for an order at which an expression is only
    partly known.  The defaults are those of the package.

For example, `PNApproximation(7//2)` truncates every series at 3.5PN,
`PNApproximation((default=7//2, waveform=3))` truncates the modes of the strain at 3PN, and
`PNApproximation(4; incomplete=TruncateIncomplete())` stops each of the package's
expressions at 4PN or at the order through which it is completely known, whichever is
lower.
"""
function PNApproximation(
    orders::NamedTuple,
    replacements::Pair...;
    coordinates=Harmonic(),
    spin_variables=ConservedNormCovariant(),
    incomplete=KeepIncomplete(),
)
    for pair ∈ replacements
        pair.first isa Quantity || throw(
            ArgumentError(
                "\nA replacement gives a quantity a value, as in `r₀′ => 2`,\n" *
                "and its key is the quantity itself, not its name.\n" *
                "Got `$(Base.repr(pair.first))`.\n" *
                "See the docstring of `PNApproximation`.",
            ),
        )
    end
    replaced(default) = Base.any(pair -> pair.first === default.first, replacements)
    kept = Base.filter(default -> !replaced(default), DEFAULTS)
    return PNApproximation(
        orders, coordinates, spin_variables, incomplete, (replacements..., kept...)
    )
end
PNApproximation(; parts...) = PNApproximation((;); parts...)
function PNApproximation(replacement::Pair, replacements::Pair...; parts...)
    return PNApproximation((;), replacement, replacements...; parts...)
end
function PNApproximation(order::Real, replacements::Pair...; parts...)
    return PNApproximation((default=order,), replacements...; parts...)
end
