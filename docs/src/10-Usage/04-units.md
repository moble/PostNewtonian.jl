# Units

The package works in units in which Newton's constant ``G`` and the
speed of light ``c`` are both 1.  In these units a length and a time
are each measured in the unit of mass, through ``G M / c^2`` and
``G M / c^3``.  The unit of mass is the user's choice: it is whatever
unit the masses of a binary are given in.  If the masses are given in
solar masses, for example, times are in units of
``G M_\odot / c^3``, about 4.93 microseconds, and lengths in units of
``G M_\odot / c^2``, about 1.48 kilometers.

## Dimensions

Each quantity of the package declares its
[`Dimension`](@ref PostNewtonian.Dimension), as a product of powers of
mass [`𝐌`](@ref PostNewtonian.𝐌), length [`𝐋`](@ref PostNewtonian.𝐋),
time [`𝐓`](@ref PostNewtonian.𝐓), and angle
[`𝐀`](@ref PostNewtonian.𝐀).  The function
[`dimension`](@ref PostNewtonian.dimension) gives it:

```jldoctest units
julia> using PostNewtonian: dimension, mass_dimension, Ω, ℰ

julia> dimension(ℰ)
𝐌 * 𝐋^2 / 𝐓^2

julia> dimension(Ω)
𝐀 / 𝐓
```

The value of a quantity `q` is in the unit of mass to the power
[`mass_dimension`](@ref PostNewtonian.mass_dimension)`(dimension(q))`,
which is the sum of the exponents of mass, length, and time.  An
angle does not change when the unit of mass does, so its exponent is
not counted.

```jldoctest units
julia> mass_dimension(dimension(ℰ))
1

julia> mass_dimension(dimension(Ω))
-1
```

So if the masses are doubled, with the spins, `v`, and `Φ` unchanged,
the energy `ℰ` doubles and the frequency `Ω` is halved.

## Angles and frequencies

Angles are in radians, so the phase `Φ` is in radians, and `Ω` is in
radians per unit of time.  Angle is a dimension of its own, following
[MohrEtAl2022](@citet), so a frequency is an angle per time, `𝐀 /
𝐓`.  A hertz is then a cycle per second, which is ``2\pi`` radians
per second.  This is not how the SI defines the hertz, as a reciprocal
second, and the difference matters: the number of hertz has to be
multiplied by ``2\pi`` to give radians per second, the unit in which
the package uses a frequency.  For example, the (2,2) mode of the
strain has the angular frequency ``2\Omega``, so a frequency
``f_{2,2}`` of that mode in hertz corresponds to ``\Omega = \pi
f_{2,2}`` in radians per second.

An angular momentum is an action per angle, as the unit J·s/rad of
``\hbar`` shows [BunkerEtAl2019](@cite).  The spins of the package,
such as [`S⃗₁`](@ref PostNewtonian.S⃗₁), are the angular momenta of
the bodies, so their dimension includes `𝐀^-1`.  Note, in particular,
that the spins are frequently defined in the post-Newtonian literature
with a further factor of ``c``, so as to not implicitly hide a half
post-Newtonian order.  At the top level, at least, this package uses
the standard physics definition so that spin angular momentum is
directly comparable to orbital angular momentum, for example.  Some
reference modules use the PN definition, however; it should be clear
in context when that is the case.

The formulas of the package are written, as the papers write them,
with ``1\,\mathrm{rad} = 1``, so an angle in a declared dimension may
be absent from the formula beside it.  For example, `Ω` is declared to
have dimensions `𝐀 / 𝐓`, but its formula, ``c^3 v^3 / (G M)``, has
the dimension `𝐓^-1`.  The complete formula would be
``(1\,\mathrm{rad})\, c^3 v^3 / (G M)``.

## The dimensions of the vocabulary and of the package's expressions

| Quantities | Dimension | Power of the mass |
| :--- | :--- | :--- |
| `G` | `𝐋^3 / (𝐌 * 𝐓^2)` | 0 |
| `c` | `𝐋 / 𝐓` | 0 |
| `M₁`, `M₂`, `M`, `μ`, `ℳ` | `𝐌` | 1 |
| `ν`, `δ`, `v`, `x`, `γₚₙ` | `Dimensionless` | 0 |
| `χ⃗₁`, `χ⃗₂`, `χ₁ˡ`, `χ₂ˡ`, `χ₁`, `χ₂`, `χ⃗₁²`, `χ⃗₂²`, `χₑ`, `χₚ` | `Dimensionless` | 0 |
| `R`, `n̂`, `λ̂`, `ℓ̂` | `Dimensionless` | 0 |
| `χ₁ˣ` to `χ₂ᶻ`, `Rʷ` to `Rᶻ` | `Dimensionless` | 0 |
| `Φ` | `𝐀` | 0 |
| `Ω` | `𝐀 / 𝐓` | −1 |
| `r`, `r₀′` | `𝐋` | 1 |
| `L⃗_N`, `S⃗₁`, `S⃗₂`, `S⃗`, `Σ⃗` | `𝐌 * 𝐋^2 / (𝐓 * 𝐀)` | 2 |
| `Λ₁`, `Λ₂`, `Λ̃`, `κ₁`, `κ₂`, `λ₁`, `λ₂` | `Dimensionless` | 0 |
| `ℰ`, `ℰ′` | `𝐌 * 𝐋^2 / 𝐓^2` | 1 |
| `ℱ` | `𝐌 * 𝐋^2 / 𝐓^3` | 0 |
| `h[ℓ, m]` | `𝐋` | 1 |
| `v̇ₜ₁` | `𝐓^-1` | −1 |

The modes `h[ℓ, m]` describe the strain times the distance to the
source, so they have the dimension of a length.  The conversion of
inputs and outputs to physical units, with Unitful.jl, will be added
in a later version.
