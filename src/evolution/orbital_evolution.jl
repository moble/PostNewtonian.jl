#
#
# `orbital_evolution(binary, scheme; Ω₁, Ωₑ, …)`, which evolves a binary forward to the
# frequency `Ωₑ` and, if `Ω₁` is given, backward to that frequency.
#
# The inputs are checked once, before the solver starts.  The result is a `Trajectory`, with
# the name of the condition that ended each direction.  An evolution that ends for any
# reason but the requested frequency logs a warning that names the reason.
