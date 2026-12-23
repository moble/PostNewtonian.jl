# # Bohé et al. (2012)
#
# [BoheEtAl2012](@Citet) compute the spin–orbit terms of the dynamics of a compact binary at
# next-to-next-to-leading order, which is 2PN beyond the leading spin–orbit terms.  This
# page transcribes four of their results for quasicircular orbits, from Section IV of
# arXiv:1212.5520v2: the separation, the precession of the orbital plane, the precession of
# the spins, and the binding energy.

@formulas module BoheEtAl2012

# ## Notation
#
# Section III A defines the mass parameters ``m \equiv m_1 + m_2``,
# ``δm \equiv m_1 - m_2``, and ``ν \equiv m_1 m_2 / m^2``.  The reduced mass ``μ = m ν``
# appears in the energy.
import PostNewtonian: M₁ as m₁, M₂ as m₂, M as m, μ, ν
@variable δm = m₁ - m₂

# Eqs. (3.1) combine the spins as
# ```math
# \begin{aligned}
# \mathbf{S} &\equiv \mathbf{S}_1 + \mathbf{S}_2 , \\
# \mathbf{Σ} &\equiv m \Big(\frac{\mathbf{S}_2}{m_2} - \frac{\mathbf{S}_1}{m_1}\Big) .
# \end{aligned}
# ```
# The spins are the vectors of constant magnitude defined by Eq. (2.9), as the package's
# are, and Section IV A notes that other spin variables change the coefficients beyond the
# leading order.  Each is ``c`` times the angular momentum of its body, ``S_A = G m_A^2
# χ_A``, as the introduction explains, so that the power of ``1/c`` isn't hidden in a spin
# variable.  This contrasts with `PostNewtonian.jl`'s definition of `S⃗₁` — which is the
# angular momentum itself; this reference module defines the spins and their combinations as
# the paper does.
import PostNewtonian: χ⃗₁, χ⃗₂
@variable S⃗₁ = G * m₁^2 * χ⃗₁
@variable S⃗₂ = G * m₂^2 * χ⃗₂
@variable S⃗ = S⃗₁ + S⃗₂
@variable Σ⃗ = m * (S⃗₂/m₂ - S⃗₁/m₁)

# Section IV A introduces the triad ``\mathbf{n} = \mathbf{x}/r``, ``\boldsymbol{\ell} =
# \mathbf{L}_\mathrm{N} / |\mathbf{L}_\mathrm{N}|``, and ``\boldsymbol{λ} =
# \boldsymbol{\ell} \times \mathbf{n}``, where ``\mathbf{x} = \mathbf{y}_1 - \mathbf{y}_2``
# is the relative position of Section III A, so ``\mathbf{n}`` points from body 2 to body 1.
# It projects the spins onto the triad, as in ``\mathbf{S} = S_n \mathbf{n} + S_λ
# \boldsymbol{λ} + S_\ell \boldsymbol{\ell}``.  The formulas in this reference don't contain
# ``S_λ`` or ``Σ_λ``, but later papers use the same spins, and their pages import all six
# components from here.
import PostNewtonian: n̂, λ̂, ℓ̂
@variable Sₙ = S⃗ ⋅ n̂
@variable Sλ = S⃗ ⋅ λ̂
@variable Sₗ = S⃗ ⋅ ℓ̂
@variable Σₙ = Σ⃗ ⋅ n̂
@variable Σλ = Σ⃗ ⋅ λ̂
@variable Σₗ = Σ⃗ ⋅ ℓ̂

# The separation ``r`` is measured in harmonic coordinates (Section IV B), in which a gauge
# constant ``r'_0`` appears in the logarithms at 3PN.  The paper notes below Eq. (4.2) that
# ``r'_0`` disappears from every observable, and the package leaves its value to the
# approximation.  Section IV A defines the orbital frequency by ``ω = \boldsymbol{λ} \cdot
# \dot{\mathbf{n}}``, and Section IV B defines ``x \equiv (G m ω / c^3)^{2/3}``.  The
# package defines `Ω`, and with it `x`, from half the frequency of the (2,2) mode.  That
# differs from ``ω`` only at 4PN, beyond the terms of this paper.
import PostNewtonian: r, r₀′, Ω as ω, x

# ## Domain
#
# The formulas of Section IV hold for orbits without eccentricity, with the spins in any
# direction.  They omit the terms quadratic in the spins, which other papers supply.
#
# The paper works in harmonic coordinates (Section I), and Section II A defines its spins as
# vectors of conserved norm under the covariant supplementary condition, so the domain names
# both.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ## The separation
#
# Section IV B expresses the separation through the parameter ``γ \equiv G m / (r c^2)``,
# and [Eq. (4.3)](@id BoheEtAl2012.Eq_4_3) gives ``γ`` in terms of ``x``:
# ```math
# \begin{aligned}
# γ = x \Bigg\{ & 1 + x \left(1 - \frac{1}{3} ν\right)
#   + x^2 \left(1 - \frac{65}{12} ν\right) \\
# &+ x^3 \left(1 + \left[-\frac{2203}{2520} - \frac{41}{192} π^2
#   - \frac{22}{3} \ln\left(\frac{r}{r'_0}\right)\right] ν + \frac{229}{36} ν^2
#   + \frac{1}{81} ν^3\right) \\
# &+ \frac{x^{3/2}}{G m^2} \left[\frac{5}{3} S_\ell + \frac{δm}{m} Σ_\ell\right]
#   + \frac{x^{5/2}}{G m^2} \left[\left(\frac{10}{3} + \frac{8}{9} ν\right) S_\ell
#   + 2 \frac{δm}{m} Σ_\ell\right] \\
# &+ \frac{x^{7/2}}{G m^2} \left[\left(5 - \frac{127}{12} ν - 6 ν^2\right) S_\ell
#   + \frac{δm}{m} \left(3 - \frac{61}{6} ν - \frac{8}{3} ν^2\right) Σ_\ell\right] \\
# &+ \mathcal{O}\left(\frac{1}{c^8}\right) \Bigg\} .
# \end{aligned}
# ```
# Through the logarithm, the 3PN term contains ``r = G m / (γ c^2)``, so Eq. (4.3) is an
# implicit equation for ``γ``, which the package solves where it assembles the separation.
@pn_expression eq="4_3" γ =
    x * @pn_expansion(
        1 +
        x * (1 - 1/3 * ν) +
        x^2 * (1 - 65/12 * ν) +
        x^3 * (
            1 +
            (-2203/2520 - 41/192 * π^2 - 22/3 * ln(r/r₀′))ν +
            229/36 * ν^2 +
            1/81 * ν^3
        ) +
        x^(3/2) / (G * m^2) * (5/3 * Sₗ + δm/m * Σₗ) +
        x^(5/2) / (G * m^2) * ((10/3 + 8/9 * ν)Sₗ + 2δm/m * Σₗ) +
        x^(7/2) / (G * m^2) * (
            (5 - 127/12 * ν - 6ν^2)Sₗ + δm/m * (3 - 61/6 * ν - 8/3 * ν^2)Σₗ
        )
    )

# ## The precession of the orbital plane
#
# Section IV A defines the precession frequency of the orbital plane by
# ``ϖ = \boldsymbol{\ell} \cdot \dot{\boldsymbol{λ}}``, and the text below Eq. (4.1) sets
# ``a_\ell \equiv r ω ϖ``, the component of the acceleration along ``\boldsymbol{\ell}``.
# [Eq. (4.4)](@id BoheEtAl2012.Eq_4_4) gives ``a_\ell`` as
# ```math
# \begin{aligned}
# a_\ell = \frac{c^4 x^{7/2}}{G^2 m^3} \Bigg\{ &
#   \left[7 S_n + 3 \frac{δm}{m} Σ_n\right]
#   + x \left[\left(-10 - \frac{29}{3} ν\right) S_n
#   + \frac{δm}{m} \left(-6 - \frac{9}{2} ν\right) Σ_n\right] \\
# &+ x^2 \left[\left(\frac{3}{2} + \frac{59}{4} ν + \frac{52}{9} ν^2\right) S_n
#   + \frac{δm}{m} \left(\frac{3}{2} + \frac{73}{8} ν + \frac{17}{6} ν^2\right) Σ_n\right]
#   \Bigg\} + \mathcal{O}\left(\frac{1}{c^8}\right) .
# \end{aligned}
# ```
@pn_expression eq="4_4" aₗ =
    c^4 * x^(7/2) / (G^2 * m^3) * @pn_expansion(
        (7Sₙ + 3δm/m * Σₙ) +
        x * ((-10 - 29/3 * ν)Sₙ + δm/m * (-6 - 9/2 * ν)Σₙ) +
        x^2 * ((3/2 + 59/4 * ν + 52/9 * ν^2)Sₙ + δm/m * (3/2 + 73/8 * ν + 17/6 * ν^2)Σₙ)
    )

# The definition of ``a_\ell`` then gives the precession frequency,
# ```math
# ϖ = \frac{a_\ell}{r ω} .
# ```
@pn_expression ϖ = @pn_expansion(aₗ) / (r * ω)

# Section IV A writes the precession of the orbital plane as
# ``\dot{\boldsymbol{\ell}} = \boldsymbol{ϖ} \times \boldsymbol{\ell}``, with the precession
# vector
# ```math
# \boldsymbol{ϖ} = ϖ \mathbf{n} .
# ```
@pn_expression ϖ⃗ = @pn_expansion(ϖ) * n̂

# ## The precession of the spins
#
# By Eq. (2.21), the spin of body 1 precesses as
# ``\dot{\mathbf{S}}_1 = \mathbf{Ω}_1 \times \mathbf{S}_1``, and
# [Eq. (4.5)](@id BoheEtAl2012.Eq_4_5) gives its precession vector for circular orbits:
# ```math
# \begin{aligned}
# \mathbf{Ω}_1 = \frac{c^3 x^{5/2}}{G m} \boldsymbol{\ell} \Bigg\{ &
#   \left(\frac{3}{4} + \frac{1}{2} ν - \frac{3}{4} \frac{δm}{m}\right)
#   + x \left[\frac{9}{16} + \frac{5}{4} ν - \frac{1}{24} ν^2
#   + \frac{δm}{m} \left(-\frac{9}{16} + \frac{5}{8} ν\right)\right] \\
# &+ x^2 \left[\frac{27}{32} + \frac{3}{16} ν - \frac{105}{32} ν^2 - \frac{1}{48} ν^3
#   + \frac{δm}{m} \left(-\frac{27}{32} + \frac{39}{8} ν - \frac{5}{32} ν^2\right)\right] \\
# &+ \mathcal{O}\left(\frac{1}{c^6}\right) \Bigg\} .
# \end{aligned}
# ```
@pn_expression eq="4_5" Ω⃗₁ =
    c^3 * x^(5/2) / (G * m) * ℓ̂ * @pn_expansion(
        (3/4 + 1/2 * ν - 3/4 * δm/m) +
        x * (9/16 + 5/4 * ν - 1/24 * ν^2 + δm/m * (-9/16 + 5/8 * ν)) +
        x^2 * (
            27/32 + 3/16 * ν - 105/32 * ν^2 - 1/48 * ν^3 +
            δm/m * (-27/32 + 39/8 * ν - 5/32 * ν^2)
        )
    )

# Below Eqs. (3.4) the paper obtains ``\mathbf{Ω}_2`` from ``\mathbf{Ω}_1`` by the
# substitution ``δm \to -δm``, which is the exchange of the labels of the bodies:
# ```math
# \mathbf{Ω}_2 = \mathbf{Ω}_1 \big|_{δm \to -δm} .
# ```
@pn_expression Ω⃗₂ = @pn_expansion(Ω⃗₁(swapped(binary)))

# ## The binding energy
#
# [Eq. (4.6)](@id BoheEtAl2012.Eq_4_6) gives the energy for circular orbits, with
# nonspinning terms that the paper takes from earlier work for completeness:
# ```math
# \begin{aligned}
# E = -\frac{μ c^2 x}{2} \Bigg\{ & 1 + x \left(-\frac{3}{4} - \frac{1}{12} ν\right)
#   + x^2 \left(-\frac{27}{8} + \frac{19}{8} ν - \frac{1}{24} ν^2\right) \\
# &+ x^3 \left(-\frac{675}{64} + \left[\frac{34445}{576} - \frac{205}{96} π^2\right] ν
#   - \frac{155}{96} ν^2 - \frac{35}{5184} ν^3\right) \\
# &+ \frac{x^{3/2}}{G m^2} \left[\frac{14}{3} S_\ell + 2 \frac{δm}{m} Σ_\ell\right]
#   + \frac{x^{5/2}}{G m^2} \left[\left(11 - \frac{61}{9} ν\right) S_\ell
#   + \frac{δm}{m} \left(3 - \frac{10}{3} ν\right) Σ_\ell\right] \\
# &+ \frac{x^{7/2}}{G m^2} \left[\left(\frac{135}{4} - \frac{367}{4} ν
#   + \frac{29}{12} ν^2\right) S_\ell
#   + \frac{δm}{m} \left(\frac{27}{4} - 39 ν + \frac{5}{4} ν^2\right) Σ_\ell\right] \\
# &+ \mathcal{O}\left(\frac{1}{c^8}\right) \Bigg\} .
# \end{aligned}
# ```
@pn_expression eq="4_6" E =
    -μ * c^2 * x / 2 * @pn_expansion(
        1 +
        x * (-3/4 - 1/12 * ν) +
        x^2 * (-27/8 + 19/8 * ν - 1/24 * ν^2) +
        x^3 * (-675/64 + (34445/576 - 205/96 * π^2)ν - 155/96 * ν^2 - 35/5184 * ν^3) +
        x^(3/2) / (G * m^2) * (14/3 * Sₗ + 2δm/m * Σₗ) +
        x^(5/2) / (G * m^2) * ((11 - 61/9 * ν)Sₗ + δm/m * (3 - 10/3 * ν)Σₗ) +
        x^(7/2) / (G * m^2) * (
            (135/4 - 367/4 * ν + 29/12 * ν^2)Sₗ + δm/m * (27/4 - 39ν + 5/4 * ν^2)Σₗ
        )
    )

#-
end # module BoheEtAl2012

@testitem "Bohé et al. (2012) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The paper treats orbits without eccentricity, with spins in any direction, in harmonic
    # coordinates and with the covariant spins of conserved norm, so precessing binaries
    # are inside, and eccentric binaries, ADM coordinates, and the canonical spins are
    # outside.  The samples' approximations supply the separation `r` and the constant
    # `r₀′`, which don't have formulas yet.
    using PostNewtonian: check_reference, BoheEtAl2012
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm, canonical

    @test isempty(
        check_reference(
            BoheEtAl2012,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(
                eccentric => harmonic, aligned_spins => adm, aligned_spins => canonical
            ),
        ),
    )
end
