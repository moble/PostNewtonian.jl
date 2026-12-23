# # Bohé et al. (2015)
#
# [BoheEtAl2015](@Citet) compute the terms quadratic in the spins of the dynamics of a
# compact binary and of its gravitational-wave energy flux at next-to-leading order, which
# is 3PN.  They model each body as a point particle whose spin induces a quadrupole.  This
# page transcribes three of their results for circular orbits with aligned spins, from
# Sections III D and IV C of arXiv:1501.01529v1: the separation, the binding energy, and
# the energy flux.

@formulas module BoheEtAl2015

# ## Notation
#
# Section III D defines the mass parameters ``m = m_1 + m_2``, ``ν = m_1 m_2 / m^2``, and
# ``δ = (m_1 - m_2) / m``.
import PostNewtonian: M as m, ν, δ

# Eq. (3.28) combines the spins as
# ```math
# \mathbf{S} = \mathbf{S}_1 + \mathbf{S}_2 , \qquad
# \mathbf{Σ} = m \left(\frac{\mathbf{S}_2}{m_2} - \frac{\mathbf{S}_1}{m_1}\right) .
# ```
# The spins are the vectors of conserved norm that Section II C constructs.  Each spin is
# ``c`` times the angular momentum of its body, ``S = G m^2 χ`` by Eq. (1.1), so no power of
# ``1/c`` is hidden in a spin.  Section III D writes the separation vector as ``\mathbf{x} =
# r \mathbf{n} = \mathbf{y}_1 - \mathbf{y}_2``, so ``\mathbf{n}`` points from body 2 to body
# 1, and introduces the triad of ``\mathbf{n}``, ``\boldsymbol{\ell} = \mathbf{n} \times
# \mathbf{v} / |\mathbf{n} \times \mathbf{v}|``, and ``\boldsymbol{λ}``, which completes it.
# It writes ``S_\ell = \mathbf{S} \cdot \boldsymbol{\ell}`` for the projection of a spin.
# This module imports ``S_\ell`` and ``Σ_\ell`` from the page of [BoheEtAl2012](@citet),
# where the spins are defined in the same way.
import ..BoheEtAl2012: Sₗ, Σₗ

# The quadrupole that a body's spin induces is proportional to the constant ``κ`` of
# Eq. (2.5), which the paper calls the quadrupolar polarisability.  The constants of the two
# bodies are ``κ_1`` and ``κ_2``, the package's `κ₁` and `κ₂`.  Below Eq. (3.28) the paper
# defines ``κ_+ = κ_1 + κ_2`` and ``κ_- = κ_1 - κ_2``, as [Marsat2014](@citet) does, and the
# module imports them from that page.
import ..Marsat2014: κ₊, κ₋

# Section III D defines the orbital frequency ``ω`` by
# ``\dot{\mathbf{n}} = ω \boldsymbol{λ}``.  It introduces ``x = (G m ω / c^3)^{2/3}`` and
# ``γ = G m / (r c^2)``, where ``r`` is the separation in harmonic coordinates.  The paper's
# ``γ`` is the package's `γₚₙ`.  The package defines `Ω`, and with it `x`, from half the
# frequency of the (2,2) mode.  That differs from ``ω`` only at 4PN, beyond the terms of
# this paper.
import PostNewtonian: x

# The paper displays only the terms quadratic in the spins, which it marks with the
# subscript SS, written `ₛₛ` in the code.  A remainder ``\mathcal{O}(n)`` stands for
# ``\mathcal{O}(1/c^n)``, as Section I says.

# ## Domain
#
# The formulas below hold for circular orbits with the spins aligned or anti-aligned with
# ``\boldsymbol{\ell}``.  Section III D explains that the separation and the frequency of a
# precessing orbit vary on the orbital timescale once the terms quadratic in the spins are
# included, and it leaves such orbits for future work.  The formulas omit the terms that do
# not depend on the spins and those linear or cubic in them, which other papers supply.
# Each body's quadrupole enters through its own constant ``κ``, so the formulas hold for
# every kind of body.
#
# The paper works in harmonic coordinates, as its abstract says, with spins of conserved
# norm under the covariant supplementary condition (Section II), so the domain names both.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isspinaligned(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ## The separation
#
# [Eq. (3.32)](@id BoheEtAl2015.Eq_3_32) gives the part of ``γ`` that is quadratic in the
# spins, in terms of ``x``:
# ```math
# \begin{aligned}
# γ_\mathrm{SS} = \frac{x}{G^2 m^4} \Bigg\{ & x^2 \bigg[
#   S_\ell^2 \left(-\frac{κ_+}{2} - 1\right)
#   + S_\ell Σ_\ell \left(-\frac{δ κ_+}{2} - δ + \frac{κ_-}{2}\right) \\
# &\qquad + Σ_\ell^2 \left(\left(\frac{δ κ_-}{4} - \frac{κ_+}{4}\right)
#   + ν \left(\frac{κ_+}{2} + 1\right)\right) \bigg] \\
# &+ x^3 \bigg[ S_\ell^2 \left(\left(-\frac{11 δ κ_-}{12} - \frac{11 κ_+}{12}
#   + \frac{14}{9}\right) + ν \left(-\frac{κ_+}{6} - \frac{1}{3}\right)\right) \\
# &\qquad + S_\ell Σ_\ell \left(\left(\frac{5 δ}{3}\right)
#   + ν \left(-\frac{δ κ_+}{6} - \frac{δ}{3} + \frac{23 κ_-}{6}\right)\right) \\
# &\qquad + Σ_\ell^2 \left(1 + ν \left(δ κ_- - κ_+ - 2\right)
#   + ν^2 \left(\frac{κ_+}{6} + \frac{1}{3}\right)\right) \bigg]
#   + \mathcal{O}(8) \Bigg\} .
# \end{aligned}
# ```
@pn_expression eq="3_32" γₛₛ =
    x / (G^2 * m^4) * @pn_expansion(
        x^2 * (
            Sₗ^2 * (-κ₊/2 - 1) + Sₗ * Σₗ * (-δ * κ₊ / 2 - δ + κ₋/2) +
            Σₗ^2 * ((δ * κ₋ / 4 - κ₊/4) + ν * (κ₊/2 + 1))
        ) +
        x^3 * (
            Sₗ^2 * ((-11δ * κ₋ / 12 - 11κ₊/12 + 14/9) + ν * (-κ₊/6 - 1/3)) +
            Sₗ * Σₗ * ((5δ/3) + ν * (-δ * κ₊ / 6 - δ/3 + 23κ₋/6)) +
            Σₗ^2 * (1 + ν * (δ * κ₋ - κ₊ - 2) + ν^2 * (κ₊/6 + 1/3))
        )
    )

# ## The binding energy
#
# [Eq. (3.33)](@id BoheEtAl2015.Eq_3_33) gives the part of the energy that is quadratic in
# the spins:
# ```math
# \begin{aligned}
# E_\mathrm{SS} = -\frac{1}{2} m ν c^2 x \frac{1}{G^2 m^4} \Bigg\{ & x^2 \bigg[
#   S_\ell^2 \left(-κ_+ - 2\right) + S_\ell Σ_\ell \left(-δ κ_+ - 2 δ + κ_-\right) \\
# &\qquad + Σ_\ell^2 \left(\left(\frac{δ κ_-}{2} - \frac{κ_+}{2}\right)
#   + ν \left(κ_+ + 2\right)\right) \bigg] \\
# &+ x^3 \bigg[ S_\ell^2 \left(\left(-\frac{5 δ κ_-}{3} - \frac{25 κ_+}{6}
#   + \frac{50}{9}\right) + ν \left(\frac{5 κ_+}{6} + \frac{5}{3}\right)\right) \\
# &\qquad + S_\ell Σ_\ell \left(\left(-\frac{5 δ κ_+}{2} + \frac{25 δ}{3}
#   + \frac{5 κ_-}{2}\right) + ν \left(\frac{5 δ κ_+}{6} + \frac{5 δ}{3}
#   + \frac{35 κ_-}{6}\right)\right) \\
# &\qquad + Σ_\ell^2 \bigg(\left(\frac{5 δ κ_-}{4} - \frac{5 κ_+}{4} + 5\right)
#   + ν \left(\frac{5 δ κ_-}{4} + \frac{5 κ_+}{4} - 10\right) \\
# &\qquad\qquad + ν^2 \left(-\frac{5 κ_+}{6} - \frac{5}{3}\right)\bigg) \bigg] \Bigg\}
#   + \mathcal{O}(8) .
# \end{aligned}
# ```
@pn_expression eq="3_33" Eₛₛ =
    -1/2 * m * ν * c^2 * x / (G^2 * m^4) * @pn_expansion(
        x^2 * (
            Sₗ^2 * (-κ₊ - 2) + Sₗ * Σₗ * (-δ * κ₊ - 2δ + κ₋) +
            Σₗ^2 * ((δ * κ₋ / 2 - κ₊/2) + ν * (κ₊ + 2))
        ) +
        x^3 * (
            Sₗ^2 * ((-5δ * κ₋ / 3 - 25κ₊/6 + 50/9) + ν * (5κ₊/6 + 5/3)) +
            Sₗ * Σₗ * (
                (-5δ * κ₊ / 2 + 25δ/3 + 5κ₋/2) + ν * (5δ * κ₊ / 6 + 5δ/3 + 35κ₋/6)
            ) +
            Σₗ^2 * (
                (5δ * κ₋ / 4 - 5κ₊/4 + 5) + ν * (5δ * κ₋ / 4 + 5κ₊/4 - 10) +
                ν^2 * (-5κ₊/6 - 5/3)
            )
        )
    )

# ## The energy flux
#
# [Eq. (4.14)](@id BoheEtAl2015.Eq_4_14) gives the part of the energy flux that is
# quadratic in the spins:
# ```math
# \begin{aligned}
# \mathcal{F}_\mathrm{SS} = \frac{32 ν^2}{5} \frac{c^5 x^5}{G} \frac{1}{G^2 m^4}
#   \Bigg\{ & x^2 \bigg[ S_\ell^2 \left(2 κ_+ + 4\right)
#   + S_\ell Σ_\ell \left(2 δ κ_+ + 4 δ - 2 κ_-\right) \\
# &\qquad + Σ_\ell^2 \left(\left(-δ κ_- + κ_+ + \frac{1}{16}\right)
#   + ν \left(-2 κ_+ - 4\right)\right) \bigg] \\
# &+ x^3 \bigg[ S_\ell^2 \left(\left(\frac{41 δ κ_-}{16} - \frac{271 κ_+}{112}
#   - \frac{5239}{504}\right) + ν \left(-\frac{43 κ_+}{4} - \frac{43}{2}\right)\right) \\
# &\qquad + S_\ell Σ_\ell \bigg(\left(-\frac{279 δ κ_+}{56} - \frac{817 δ}{56}
#   + \frac{279 κ_-}{56}\right) \\
# &\qquad\qquad + ν \left(-\frac{43 δ κ_+}{4} - \frac{43 δ}{2}
#   + \frac{κ_-}{2}\right)\bigg) \\
# &\qquad + Σ_\ell^2 \bigg(\left(\frac{279 δ κ_-}{112} - \frac{279 κ_+}{112}
#   - \frac{25}{8}\right) + ν \left(\frac{45 δ κ_-}{16} + \frac{243 κ_+}{112}
#   + \frac{344}{21}\right) \\
# &\qquad\qquad + ν^2 \left(\frac{43 κ_+}{4} + \frac{43}{2}\right)\bigg) \bigg]
#   + \mathcal{O}(7) \Bigg\} .
# \end{aligned}
# ```
# Below the equation, the paper writes the balance equation as
# ``\mathcal{F} = -\mathrm{d}E/\mathrm{d}t``, so ``\mathcal{F}`` has the sign of the
# package's `ℱ`.
@pn_expression eq="4_14" ℱₛₛ =
    32ν^2/5 * c^5 * x^5 / G / (G^2 * m^4) * @pn_expansion(
        x^2 * (
            Sₗ^2 * (2κ₊ + 4) + Sₗ * Σₗ * (2δ * κ₊ + 4δ - 2κ₋) +
            Σₗ^2 * ((-δ * κ₋ + κ₊ + 1/16) + ν * (-2κ₊ - 4))
        ) +
        x^3 * (
            Sₗ^2 * ((41δ * κ₋ / 16 - 271κ₊/112 - 5239/504) + ν * (-43κ₊/4 - 43/2)) +
            Sₗ * Σₗ * (
                (-279δ * κ₊ / 56 - 817δ/56 + 279κ₋/56) +
                ν * (-43δ * κ₊ / 4 - 43δ/2 + κ₋/2)
            ) +
            Σₗ^2 * (
                (279δ * κ₋ / 112 - 279κ₊/112 - 25/8) +
                ν * (45δ * κ₋ / 16 + 243κ₊/112 + 344/21) +
                ν^2 * (43κ₊/4 + 43/2)
            )
        )
    )

#-
end # module BoheEtAl2015

@testitem "Bohé et al. (2015) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The paper treats aligned spins of any bodies on orbits without eccentricity, in
    # harmonic coordinates and with the covariant spins of conserved norm, so a precessing
    # binary, an eccentric binary with aligned spins, ADM coordinates, and the canonical
    # spins are outside.  The
    # constant `κ` of a black hole is 1, so `κ₋` vanishes except on the binaries with a
    # neutron star, `with_star` and `two_stars`.
    using PostNewtonian: check_reference, BoheEtAl2015
    using .ReferenceSamples: aligned_spins, equal_masses, with_star, two_stars
    using .ReferenceSamples: precessing, eccentric_aligned, harmonic, adm, canonical

    @test isempty(
        check_reference(
            BoheEtAl2015,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            two_stars => harmonic,
            with_star => harmonic;
            outside=(
                precessing => harmonic,
                eccentric_aligned => harmonic,
                aligned_spins => adm,
                aligned_spins => canonical,
            ),
        ),
    )
end
