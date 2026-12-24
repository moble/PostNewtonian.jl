```@meta
CurrentModule = PostNewtonian
```

# Evolving a binary

[`orbital_evolution`](@ref) finds how a binary changes with time, from
the frequency that it is given to a later one and, if asked, back to
an earlier one.  This page evolves a binary of two black holes whose
spins precess, in both directions, and shows how the result is read.
How an evolution works is described on the page
[How a binary is evolved](@ref).

## The binary and the scheme

An evolution needs a binary and a scheme:

```jldoctest evolution
julia> using PostNewtonian

julia> using PostNewtonian: TaylorT4

julia> binary = BBH(; M₁=0.6, M₂=0.4, v=0.25,
           χ⃗₁=(0.5, 0.0, 0.3), χ⃗₂=(0.0, -0.4, 0.1));

julia> scheme = TaylorT4(PNApproximation(7//2));
```

The scheme determines how the post-Newtonian series are turned into
the rate of change of `v`, and it stores the approximation, which is
3.5PN here.  With `PNApproximation()`, every known term is kept.
[`TaylorT1`](@ref), [`TaylorT4`](@ref), and [`TaylorT5`](@ref) use the
same series and differ only in where they are truncated, so the
differences between their results are a measure of the terms that are
left out.

The binary has to be one of two black holes, because each of these
schemes includes the energy and the angular momentum that the horizons
absorb, and the package has the rates of absorption only for such a
binary.  One with a neutron star can't be evolved yet.  A state by
itself doesn't store information about the types of bodies, so a
binary made of the state alone can't be evolved either, and the error
gives the reason:

```jldoctest evolution
julia> orbital_evolution(Binary(binary.state), scheme)
ERROR: ArgumentError:
Every TaylorT scheme includes the absorption at the horizons
of the bodies, whose rates the package has only for a binary
of two black holes.  So a binary with a neutron star, or one
without bodies, cannot be evolved yet.
[...]
```

## An evolution in both directions

The evolution runs forward in time to the *latest frequency*, `Ωₗ`,
and, if the *earliest frequency* `Ωₑ` is given, backward in time to
that.  Each is an orbital angular frequency, in units with `G = c =
1`.  These two keywords don't have ASCII spellings yet.  The total
mass of this binary is 1, so the evolution below runs from about `v =
0.2` through 0.25, where the binary is given, to about `v = 0.4`.

```jldoctest evolution
julia> Ωₑ, Ωₗ = 0.2^3, 0.4^3;

julia> trajectory = orbital_evolution(binary, scheme; Ωₑ, Ωₗ);

julia> using PostNewtonian: terminated_by, times, v, Φ

julia> terminated_by(trajectory)
(backward = :Ωₑ, forward = :Ωₗ)

julia> round.(extrema(times(trajectory)); sigdigits=3)
(-27100.0, 5050.0)

julia> round.(extrema(v(trajectory)); digits=4)
(0.2, 0.4)
```

[`terminated_by`](@ref) returns the condition that ended each
direction.  An evolution may end before it reaches the frequency that
was asked for, as when the series fail at a high frequency.  It then
logs a warning in which the condition is named, unless `quiet=true` is
given.  Without `Ωₗ`, the latest frequency is the one at `v = 1`.

## Reading the trajectory

The result is a [`Trajectory`](@ref), a vector of binaries in the
order of time, one for each step of the solver.  The binary that was
given is at the time 0.  Called with a time, the trajectory gives the
binary at any time between the first and the last:

```jldoctest evolution
julia> trajectory(0.0) == binary
true

julia> round(v(trajectory(-20_000.0)); digits=3)
0.206
```

A quantity called on the trajectory gives its value at each step.  The
direction `ℓ̂` of the orbital axis, for example, shows the precession.
Here is the largest angle, in degrees, between that axis and its
direction at the time 0:

```jldoctest evolution
julia> using PostNewtonian: ℓ̂

julia> using LinearAlgebra: ⋅

julia> cosines = [axis ⋅ ℓ̂(binary) for axis ∈ ℓ̂(trajectory)];

julia> round(rad2deg(acos(minimum(cosines))); digits=1)
21.5
```

A keyword of the solver, such as `reltol`, is passed through to it, in
both directions.  With `saveat`, for example, the trajectory has only
the times that are given, which may be negative:

```jldoctest evolution
julia> saveat = -20_000:5_000:5_000;

julia> sampled = orbital_evolution(binary, scheme; Ωₑ, Ωₗ, saveat);

julia> times(sampled) == saveat
true
```

The solver takes steps in one direction only, so an evolution in both
directions has two solutions, which the trajectory joins into one
vector.  The solver's own output for either direction is an
`ODESolution`, a type of the package SciMLBase, which is loaded with
PostNewtonian:

```jldoctest evolution
julia> using PostNewtonian.SciMLBase: ODESolution

julia> backward = ODESolution(trajectory, :backward);

julia> backward.t[1], backward.t[end] == times(trajectory)[1]
(0.0, true)
```

Its times fall from 0 to the earliest, while those of the trajectory
rise.  `ODESolution(trajectory, :forward)` is the other one.
