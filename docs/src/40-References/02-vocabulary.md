# The shared vocabulary

The vocabulary is the set of symbols that many papers share, such as
the masses, the spins, and the orbital variables.  Each is defined
once, in the formula module
[`PNVariables`](@ref PostNewtonian.PNVariables), with a docstring that
gives its definition and its source.  Every name of the vocabulary is
public in `PostNewtonian`, in both of its spellings, but none is
exported, because a user may want the same names for variables of
their own.  A user writes `PostNewtonian.M₁` or
`using PostNewtonian: M₁`, and a formula module imports a symbol
under the spelling of its paper, as in
`import PostNewtonian: M₁ as m₁`.

## Conventions

The definitions follow those of the LVK, in the introduction to
GWTC-4.0 [AbacEtAl2025](@cite).  Each docstring cites the papers
that the LVK cites for the definition, except a contribution to a
conference volume by Kafka (1988), which the LVK cites for `ℳ`.  The
package differs from the LVK in a few ways, each of which is stated
in the docstring concerned.

- The labels of the bodies aren't ordered.  The LVK labels the
  heavier body 1, and that labeling is recommended here but not
  required, so the vocabulary doesn't define a mass ratio `q`, whose
  meaning would depend on the order.  A combination that the LVK
  writes for ``M_1 \geq M_2``, such as `χₚ` and `Λ̃`, is written here
  so that its value doesn't depend on the labels.
- The spins, such as `S⃗₁`, are ``c`` times the angular momentum of
  each body, as in [BoheEtAl2012](@citet), so that a spin doesn't
  hide a power of ``1/c``.  The Newtonian orbital angular momentum
  `L⃗_N` is an angular momentum, so the total angular momentum is
  ``\vec{L} + \vec{S}/c``.
- The LVK reports `χₑ` and `χₚ` at infinite separation, after
  evolving the spins back from a reference frequency
  [AbacEtAl2025a](@cite), while the package gives them at the
  instant of the binary.

The dimension of each quantity is listed below; what a dimension
means here is explained on the page on [units](@ref "Units").

## Masses

| Name | ASCII | Meaning | Dimension |
| :--- | :--- | :--- | :--- |
| [`M₁`](@ref PostNewtonian.M₁) | `M1` | mass of body 1 | `𝐌` |
| [`M₂`](@ref PostNewtonian.M₂) | `M2` | mass of body 2 | `𝐌` |
| [`M`](@ref PostNewtonian.M) | `total_mass` | `M₁ + M₂` | `𝐌` |
| [`μ`](@ref PostNewtonian.μ) | `reduced_mass` | `M₁ M₂ / M` | `𝐌` |
| [`ν`](@ref PostNewtonian.ν) | `reduced_mass_ratio` | `μ / M` | `Dimensionless` |
| [`δ`](@ref PostNewtonian.δ) | `mass_difference_ratio` | `(M₁ - M₂) / M` | `Dimensionless` |
| [`ℳ`](@ref PostNewtonian.ℳ) | `chirp_mass` | `ν^(3/5) M` | `𝐌` |

## Constants, the orbit, and the frame

| Name | ASCII | Meaning | Dimension |
| :--- | :--- | :--- | :--- |
| [`G`](@ref PostNewtonian.G) | `G` | Newton's constant, 1 | `𝐋^3 / (𝐌 * 𝐓^2)` |
| [`c`](@ref PostNewtonian.c) | `c` | the speed of light, 1 | `𝐋 / 𝐓` |
| [`v`](@ref PostNewtonian.v) | `v` | the frequency parameter | `Dimensionless` |
| [`x`](@ref PostNewtonian.x) | `x` | `v²` | `Dimensionless` |
| [`Φ`](@ref PostNewtonian.Φ) | `Phi` | the phase of the modes | `𝐀` |
| [`Ω`](@ref PostNewtonian.Ω) | `Omega` | `c³ v³ / (G M)` | `𝐀 / 𝐓` |
| [`R`](@ref PostNewtonian.R) | `R` | the orientation of the frame | `Dimensionless` |
| [`n̂`](@ref PostNewtonian.n̂) | `n_hat` | from body 2 to body 1 | `Dimensionless` |
| [`λ̂`](@ref PostNewtonian.λ̂) | `lambda_hat` | `ℓ̂ × n̂` | `Dimensionless` |
| [`ℓ̂`](@ref PostNewtonian.ℓ̂) | `ell_hat` | along the orbital angular velocity | `Dimensionless` |
| [`γₚₙ`](@ref PostNewtonian.γₚₙ) | `inverse_separation` | `G M / (r c²)` | `Dimensionless` |
| [`r`](@ref PostNewtonian.r) | `separation` | the separation of the bodies | `𝐋` |
| [`r₀′`](@ref PostNewtonian.r₀′) | `r0prime` | the gauge constant of the logarithms | `𝐋` |
| [`L⃗_N`](@ref PostNewtonian.L⃗_N) | `L_N` | `μ r² Ω ℓ̂` | `𝐌 * 𝐋^2 / (𝐓 * 𝐀)` |

## Spins

| Name | ASCII | Meaning | Dimension |
| :--- | :--- | :--- | :--- |
| [`χ⃗₁`](@ref PostNewtonian.χ⃗₁) | `chi1` | dimensionless spin of body 1 | `Dimensionless` |
| [`χ⃗₂`](@ref PostNewtonian.χ⃗₂) | `chi2` | dimensionless spin of body 2 | `Dimensionless` |
| [`χ₁ˡ`](@ref PostNewtonian.χ₁ˡ) | `chi1_ell` | `χ⃗₁ ⋅ ℓ̂` | `Dimensionless` |
| [`χ₂ˡ`](@ref PostNewtonian.χ₂ˡ) | `chi2_ell` | `χ⃗₂ ⋅ ℓ̂` | `Dimensionless` |
| [`χ₁`](@ref PostNewtonian.χ₁) | `chi1_magnitude` | `√(χ⃗₁ ⋅ χ⃗₁)` | `Dimensionless` |
| [`χ₂`](@ref PostNewtonian.χ₂) | `chi2_magnitude` | `√(χ⃗₂ ⋅ χ⃗₂)` | `Dimensionless` |
| [`χₑ`](@ref PostNewtonian.χₑ) | `chi_eff` | `(M₁ χ₁ˡ + M₂ χ₂ˡ) / M` | `Dimensionless` |
| [`χₚ`](@ref PostNewtonian.χₚ) | `chi_p` | the effective precession spin | `Dimensionless` |
| [`S⃗₁`](@ref PostNewtonian.S⃗₁) | `S1` | `G M₁² χ⃗₁` | `𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)` |
| [`S⃗₂`](@ref PostNewtonian.S⃗₂) | `S2` | `G M₂² χ⃗₂` | `𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)` |
| [`S⃗`](@ref PostNewtonian.S⃗) | `total_spin` | `S⃗₁ + S⃗₂` | `𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)` |
| [`Σ⃗`](@ref PostNewtonian.Σ⃗) | `Sigma` | `M (S⃗₂ / M₂ - S⃗₁ / M₁)` | `𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)` |

## Parameters of the bodies

These are the ways in which a body differs from a point mass.  The
vocabulary declares each without a formula, and the bodies of a
binary give it a value, through the formula module
[`BodyVariables`](@ref PostNewtonian.BodyVariables): a black hole has
`Λ = 0` and `κ = λ = 1`, and a
[`NeutronStar`](@ref PostNewtonian.NeutronStar) stores its own.  On a
binary without bodies, a call with an approximation raises
[`MissingVariable`](@ref PostNewtonian.MissingVariable) unless the
approximation replaces it, and a call without one raises
[`MissingApproximation`](@ref PostNewtonian.MissingApproximation),
as for any variable without a formula.

| Name | ASCII | Meaning | Dimension |
| :--- | :--- | :--- | :--- |
| [`Λ₁`](@ref PostNewtonian.Λ₁) | `Lambda1` | tidal deformability of body 1 | `Dimensionless` |
| [`Λ₂`](@ref PostNewtonian.Λ₂) | `Lambda2` | tidal deformability of body 2 | `Dimensionless` |
| [`Λ̃`](@ref PostNewtonian.Λ̃) | `Lambda_tilde` | combined tidal deformability | `Dimensionless` |
| [`κ₁`](@ref PostNewtonian.κ₁) | `kappa1` | spin-induced quadrupole of body 1 | `Dimensionless` |
| [`κ₂`](@ref PostNewtonian.κ₂) | `kappa2` | spin-induced quadrupole of body 2 | `Dimensionless` |
| [`λ₁`](@ref PostNewtonian.λ₁) | `lambda1` | spin-induced octupole of body 1 | `Dimensionless` |
| [`λ₂`](@ref PostNewtonian.λ₂) | `lambda2` | spin-induced octupole of body 2 | `Dimensionless` |

`Λ̃` has the formula of the LVK in `Λ₁` and `Λ₂`, so it raises
`MissingVariable` exactly when they do.

## Notation that papers share

Some components of the spins are written in the same way by several
papers, such as the component `Sˡ = S⃗ ⋅ ℓ̂` of the total spin along
`ℓ̂`.  They are defined once, in `PostNewtonian.PNVariables`, so that
every paper that uses one names the same quantity, but the package
itself doesn't use them, so they are neither public nor brought into
`PostNewtonian`.  A page imports one from `PNVariables` under the
paper's spelling, as in
`import PostNewtonian.PNVariables: Sˡ as Sₗ`.  The components are
[`Sⁿ`](@ref PostNewtonian.PNVariables.Sⁿ),
[`Sˡ`](@ref PostNewtonian.PNVariables.Sˡ),
[`Sλ`](@ref PostNewtonian.PNVariables.Sλ),
[`Σⁿ`](@ref PostNewtonian.PNVariables.Σⁿ),
[`Σˡ`](@ref PostNewtonian.PNVariables.Σˡ), and
[`Σλ`](@ref PostNewtonian.PNVariables.Σλ).  A component joins them
only when a loaded page needs it.

## Components that a state stores

A state stores numbers, so the vectors and the rotor of a
[`Quasispherical`](@ref PostNewtonian.Quasispherical) state are stored
as their components in the inertial frame: `χ₁ˣ`, `χ₁ʸ`, and `χ₁ᶻ` of
`χ⃗₁`, the same for `χ⃗₂`, and `Rʷ`, `Rˣ`, `Rʸ`, and `Rᶻ` of `R`, all
`Dimensionless`.  They are quantities of `PNVariables`, such as
[`χ₁ˣ`](@ref PostNewtonian.PNVariables.χ₁ˣ) and
[`Rʷ`](@ref PostNewtonian.PNVariables.Rʷ), with formulas that read
them from the vectors and the rotor, so that a state of any type can
be made from any binary.  They are not public, because formulas use
the vectors.

## Symbols on the pages of papers

A symbol that one paper introduces and a few others use is defined on
the page of the paper that introduces it, and the others import it
from there, as in `import ..Marsat2014: κ₊, κ₋`.  None of these pages
is loaded yet.

| Symbols | Defined by | Imported by |
| :--- | :--- | :--- |
| `κ₊`, `κ₋`, `λ₊`, `λ₋` | [Marsat2014](@citet) | [BoheEtAl2015](@citet) (`κ₊`, `κ₋`) |
| `rₕ₁`, `Ωₕ₁` | [Alvi2001](@citet) | — |
| `S⃗₀⁺`, `S⃗₀⁻` | [BuonannoEtAl2012](@citet) | [BoyleEtAl2014](@citet) |

## What the vocabulary leaves out

- The mass ratio `q`, because the labels of the bodies aren't
  ordered.  A page that uses a mass ratio defines its own.
- The symmetric and antisymmetric spins `χ⃗ₛ` and `χ⃗ₐ`, and their
  components along `ℓ̂`, because no page imports them, and papers use
  the same symbols both for the vectors and for their components.
- The many components of the spins that the old package defined,
  such as `sₗ` and `σₗ`, which belong on the pages of the papers that
  use them.
- The tilts of the spins, the inclination, the total angular momentum
  `J⃗`, the compactness, and the radii of the bodies, because no page
  imports them, and their meaning depends on a frame or on a model of
  the star that the package doesn't have.
- The tidal parameter `δΛ̃`, because no page imports it, and papers
  normalize it differently.
- The radial velocity `ṙ` and the velocity `v⃗`, which wait for a
  state of an eccentric orbit.
