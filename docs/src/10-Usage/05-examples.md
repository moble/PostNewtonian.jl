# Example binaries

The package provides two binaries from numerical relativity whose
spins give large recoils, and random binaries drawn from the prior
with which the LIGO, Virgo, and KAGRA collaborations (the LVK) analyze
each event.  Their state is
[`Quasispherical`](@ref PostNewtonian.Quasispherical), which allows
the spins to precess, and they are evolved as shown on the page
[Evolving a binary](@ref), with one exception, which is given below.

## Named configurations

[`superkick`](@ref PostNewtonian.superkick) is a binary in the
"superkick" configuration: equal masses, and spins of equal magnitude
that point in opposite directions in the orbital plane.
[CampanelliEtAl2007a](@citet) predicted that these spins give the
remnant a large recoil, and [GonzalezEtAl2007](@citet) and
[CampanelliEtAl2007b](@citet) found it in simulations.
[`hangup_kick`](@ref PostNewtonian.hangup_kick) is a binary in the
"hangup kick" configuration of [LoustoZlochower2011](@citet), which
gives a larger recoil: its spins are tilted from the orbital axis by
the same angle, with opposite projections on the orbital plane.

Each function takes the magnitude `χ` of the spins and the frequency
parameter `v` as keywords, and `hangup_kick` takes the polar angle `θ`
and the azimuth `ϕ` as well, whose defaults are those of a simulation
of [LoustoHealy2019](@citet):

```jldoctest examples
julia> using PostNewtonian

julia> using PostNewtonian: superkick, hangup_kick, χ⃗₁, χ⃗₂

julia> kick = superkick(; v=0.25);

julia> χ⃗₁(kick) == -χ⃗₂(kick)
true

julia> hangup = hangup_kick(; chi=0.9);

julia> abs(χ⃗₁(hangup)) ≈ 0.9
true
```

The recoil itself is made in the merger, which post-Newtonian
approximations do not describe, so these binaries are starting points
for an inspiral, not predictions of the recoil.  The binary of
`superkick` can't be evolved as it is, because its spins lie exactly
along the separation `n̂`, where the rates at which the horizons
absorb energy are `NaN`.

## Random binaries

`rand(BBH)` draws a binary of two black holes from the prior with
which the LVK analyzes each event, as described in Sec. 5.5 of
[AbacEtAl2026](@cite), with the default ranges of their sampling
software, Bilby [AshtonEtAl2018](@cite).  The total mass is 1, and the
prior is uniform in both masses, with `M₁ ≥ M₂` and a mass ratio of
at least 1/8.  The magnitude of each spin is uniform up to 0.99, and
its direction is isotropic.  The orientation of the binary is
uniform on the rotations, `v` is 1/5, and the phase `Φ` is 0.

The ranges are those of [`LVKPrior`](@ref PostNewtonian.LVKPrior),
whose keywords narrow them, and from which `rand` draws with any
random-number generator, in any floating-point type.  Many binaries
are drawn from the prior, as below, rather than from the type, since
`rand(BBH, 10)` is a vector whose element type is abstract:

```jldoctest examples
julia> using PostNewtonian: LVKPrior, χ₁, χ₂

julia> using Random: Xoshiro

julia> rand(BBH) isa eltype(LVKPrior(BBH))
true

julia> draws = rand(Xoshiro(1), LVKPrior(BBH; chi_max=0.5), 10);

julia> all(binary -> max(χ₁(binary), χ₂(binary)) ≤ 0.5, draws)
true

julia> using PostNewtonian: Quasispherical

julia> rand(LVKPrior(BBH, BigFloat)) isa BBH{Quasispherical{BigFloat}}
true
```

A random binary with spins along the orbital axis is
`aligned(rand(BBH))`, which keeps the components of the spins along
that axis.  Its spins then follow Bilby's prior for aligned spins,
which the LVK uses so that an analysis with aligned spins has the
same prior as one with precessing spins:

```jldoctest examples
julia> using PostNewtonian: aligned

julia> aligned(rand(BBH)) isa BBH{Quasicircular{Float64}}
true
```

Binaries with neutron stars don't have random draws yet, because a
neutron star needs the constants `κ` and `λ` as well as its tidal
deformability `Λ`, and the package does not yet relate them.
