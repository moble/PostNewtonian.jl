```@meta
CurrentModule = PostNewtonian
```

# Adding a paper

This page will show how the formulas of a paper are transcribed into
a reference module.  So far, it shows how the module is tested once
it is written.

## The item that checks a reference module

Each file in `src/references/` has a test item below its module that
calls [`check_reference`](@ref) on the module.  The call evaluates
every formula of the module on sample binaries inside its domain, in
`Float64`, in `BigFloat`, and in a number type that refuses
floating-point numbers, so a number rounded anywhere in the code
evaluated on the samples is found.  A wrong exact coefficient or sign
is not found, since the values aren't compared with the paper.  The
call also requires every formula to refuse the samples outside the
domain.  It returns one sentence for each problem, and the item tests
that it doesn't return any.  This is the item of
[BoheEtAl2012](@citet), with its comment shortened:

```julia
@testitem "Bohé et al. (2012) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # The paper treats orbits without eccentricity, with spins in any
    # direction, in harmonic coordinates and with the covariant spins
    # of conserved norm.
    using PostNewtonian: check_reference, BoheEtAl2012
    using .ReferenceSamples: aligned_spins, equal_masses, precessing
    using .ReferenceSamples: eccentric, harmonic, adm, canonical

    @test isempty(
        check_reference(
            BoheEtAl2012,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(
                eccentric => harmonic,
                aligned_spins => adm,
                aligned_spins => canonical,
            ),
        ),
    )
end
```

The item is named after the paper, as "… upholds the contract of a
reference module," and its comment states which binaries and which
conventions the paper treats, and so which samples are inside the
domain and which are outside.  A sample is a binary and an
approximation, written as a pair.  The domain is thus stated twice,
once by the module's `iscompatible` and once by the item, so a
condition that one of them lacks is found, provided that the samples
include a binary on each side of it.  A condition that wrongly
excludes eccentric orbits isn't found yet, for the reason given under
"The samples."  A domain that doesn't restrict the coordinates or the
spin variables admits them all, so its item has a sample with `adm`
inside, as the item of [Favata2008](@citet) does.

A family of modes is evaluated for `2 ≤ ℓ ≤ 8` by default, and the
keywords `ℓₘᵢₙ` and `ℓₘₐₓ` change the range, as `ℓₘᵢₙ=0` does for the
supermomentum of [MitmanEtAl2022](@citet).  If an item takes more
than a minute, its `ℓₘₐₓ` is lowered, and its comment gives the
reason.  A general formula that is used at higher `ℓ` needs a second
call at that `ℓ`, as the item of [Blanchet2013](@citet) has.

## The samples

The samples are in the test module `ReferenceSamples`, in
`test/references/samples.jl`.  Masses are in units of the total mass,
and every binary has `v = 1/4`.

- `aligned_spins`: two black holes with masses 0.6 and 0.4, and spins
  aligned or antialigned with the orbital angular momentum.
- `equal_masses`: the same with equal masses and equal spins.
- `precessing`: two black holes with spins in any direction.
- `with_star`: a black hole and a neutron star, a `BHNS`.
- `two_stars`: two neutron stars, an `NSNS`.
- `small_κ`: two neutron stars with `κ₁ κ₂ < 1`, where the effective
  spins of [BuonannoEtAl2012](@citet) are real.
- `without_bodies`: the state of `aligned_spins` without the kinds of
  its bodies.
- `eccentric` and `unbound`: orbits of a state of `ReferenceSamples`,
  which stores only `v` and `Φ`, with spins in any direction.
- `eccentric_aligned`, `eccentric_nonspinning`, and
  `eccentric_black_holes`: eccentric orbits of the same state with
  aligned spins, without spins, and of two black holes.  Each is
  refused only for its orbit by a domain that admits the rest, so it
  shows that `isnoneccentric` is in that domain.

The states of the package don't describe eccentric or unbound orbits
yet, so `eccentric` and `unbound` can be used only outside a domain.
The approximations are `harmonic`, `adm`, and `canonical`, which
differ in their coordinates and their spin variables.  Each supplies
the separation `r` as 16 and the constant `r₀′` of
[BoheEtAl2012](@citet) as 3/2, until each has a formula.  A paper with
open functions, such as [BiniDamour2013b](@citet), needs an
approximation of its own in its item, which supplies a value for each
function, as `undetermined` does for that paper.

## Submodules

A call of `check_reference` checks only the formulas of the module
that it is given.  A submodule with a domain of its own, such as
`Kidder1995.CircularOrbits` for orbits without eccentricity, needs a
call of its own, in the same item.  The test item "Every formula
module in `src/references` has its contract checked" parses every file
in `src/references/` and fails if a formula module of a file,
submodules included, doesn't have a call.

## The homogeneity of the series

A new reference module doesn't need an item of its own for the
homogeneity of its series.  The item "The series of the reference
modules and the package's expressions are homogeneous" evaluates each
series at two speeds, on the samples `aligned_spins`, `precessing`,
`with_star`, and `two_stars` that the domain of its module admits,
with modes for `2 ≤ ℓ ≤ 8`.  In a correct series, the coefficient of
the power `k` of `1/c` scales with the speed as `v^(p + k)`, where `p`
is one number for the whole series, so a power counted twice, not
counted, or placed wrongly is found.

Nor does it need an item for the conventions that its domain doesn't
restrict.  The item "The reference modules read only conventions that
their domains require" evaluates every formula of a module whose
domain admits both harmonic and ADM coordinates, or both the covariant
and the canonical spins, under each, and requires the values to be
equal exactly.
