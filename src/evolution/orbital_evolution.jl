# `orbital_evolution`, which evolves a binary under a scheme.

"""
    orbital_evolution(binary, scheme; Ωₑ, Ωₗ, quiet, solver_keywords...)
    orbital_evolution(binary; keywords...)
    orbital_evolution(M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ; keywords...)

Evolve `binary` under `scheme`, and return a `Trajectory`.

The evolution runs forward from the binary to the latest frequency, `Ωₗ`, and also backward
to the earliest, `Ωₑ`, if that is given.  It may end sooner, when one of the conditions of
[`termination`](@ref) fails, and [`terminated_by`](@ref) names the condition that ended each
direction.  An evolution that ends for any reason but the requested frequency logs a
warning, unless `quiet` is true.  A keyword of the solver passes through, apart from those
that choose what the solver saves, because a trajectory is the whole of the solver's output.

The second form uses the default scheme with its documented default approximation.  The
third is the form of earlier versions of this package: it builds the binary from the masses,
the spins, and the initial frequency, and the scheme from the keywords, and calls the first.
"""
function orbital_evolution end
