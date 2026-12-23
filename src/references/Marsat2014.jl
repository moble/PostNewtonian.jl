# # Marsat (2014)
#
# [Marsat2014](@Citet) computes the terms cubic in the spins of the dynamics of a compact
# binary and of its gravitational-wave energy flux, at their leading order, which is 3.5PN.
# The paper models each body as a point particle whose quadrupole and octupole are induced
# by its spin.  This page transcribes three of its results for circular orbits with aligned
# spins, from Section VI C of arXiv:1411.4118v2: the separation, the binding energy, and the
# energy flux.

@formulas module Marsat2014

# ## Notation
#
# Section VI B defines ``ν = m_1 m_2 / m^2`` and ``δ = (m_1 - m_2) / m``, where
# ``m = m_1 + m_2`` is the total mass.
import PostNewtonian: M as m, ν, δ

# From the spins ``\mathbf{S}_1`` and ``\mathbf{S}_2``, Section VI B defines
# ```math
# \mathbf{S} \equiv \mathbf{S}_1 + \mathbf{S}_2 , \qquad
# \mathbf{Σ} \equiv m \left(\frac{\mathbf{S}_2}{m_2} - \frac{\mathbf{S}_1}{m_1}\right) .
# ```
# The spins are the vectors of conserved norm that Section III constructs, as the package's
# are.  Each is ``c`` times the angular momentum of its body, ``S_A = G m_A^2 χ_A``, as
# Section I explains, so no power of ``1/c`` is hidden in a spin.  Section VI B also defines
# ``\boldsymbol{x} = r \boldsymbol{n} = \boldsymbol{y}_1 - \boldsymbol{y}_2``, so
# ``\boldsymbol{n}`` points from body 2 to body 1.  Section VI C defines the unit vector
# ``\boldsymbol{λ}`` and the orbital frequency ``ω`` by ``\dot{\boldsymbol{n}} = ω
# \boldsymbol{λ}``, and the normal to the orbital plane by ``\boldsymbol{\ell} =
# \boldsymbol{n} \times \boldsymbol{λ}``.  Since ``\boldsymbol{v} = r ω \boldsymbol{λ}`` on
# a circular orbit, ``\boldsymbol{\ell}`` lies along the Newtonian orbital angular momentum,
# as the package's `ℓ̂` does.  The paper writes ``S_\ell = \mathbf{S} \cdot
# \boldsymbol{\ell}`` for the component of ``\mathbf{S}`` along ``\boldsymbol{\ell}``, and
# ``Σ_\ell`` likewise.  This module imports them from the page of [BoheEtAl2012](@citet),
# where the spins are defined in the same way.
import ..BoheEtAl2012: Sₗ, Σₗ

# Section IV introduces the constants that set the multipoles induced by the spin of a body:
# ``κ`` for the quadrupole, in Eq. (4.7), and ``λ`` for the octupole, in Eq. (4.11).  Its
# last paragraph says that the numerical factors are arranged so that ``κ = λ = 1`` for a
# black hole.  This ``λ`` is unrelated to the unit vector ``\boldsymbol{λ}``.  From Eqs.
# (5.8) on, the paper writes ``κ_1``, ``κ_2``, ``λ_1``, and ``λ_2`` for the constants of the
# two bodies, which are the package's `κ₁`, `κ₂`, `λ₁`, and `λ₂`.  Section VI B defines
# ``κ_\pm = κ_1 \pm κ_2`` and ``λ_\pm = λ_1 \pm λ_2``, which the module defines.
import PostNewtonian: κ₁, κ₂, λ₁, λ₂

# The sum of the two quadrupole constants is ``κ_+``.
@variable κ₊ = κ₁ + κ₂

# Their difference is ``κ_-``.
@variable κ₋ = κ₁ - κ₂

# The sum of the two octupole constants is ``λ_+``.
@variable λ₊ = λ₁ + λ₂

# Their difference is ``λ_-``.
@variable λ₋ = λ₁ - λ₂

# Section VI C introduces ``γ = G m / (r c^2)`` and ``x = (G m ω / c^3)^{2/3}``, where
# ``r`` is the separation in harmonic coordinates.  The paper's ``γ`` is the package's
# `γₚₙ`.  The package defines `x` from half the frequency of the (2,2) mode.  That differs
# from ``ω`` only at 4PN, beyond the terms of this paper.
import PostNewtonian: x

# A remainder ``\mathcal{O}(n)`` stands for ``\mathcal{O}(1/c^n)``, as Section I says.
# Section I also abbreviates the terms without spins as NS, and those linear, quadratic,
# and cubic in the spins as SO, SS, and SSS, which are written `ₛₒ`, `ₛₛ`, and `ₛₛₛ` in the
# code.  Section VI C gives only the leading term at each order in the spins, and refers to
# the review of [Blanchet2013](@citet) for the rest.  The remainder ``\mathcal{O}(2)`` of
# each coefficient below therefore stands for corrections of relative order 1PN that the
# paper does not give.  The terms cubic in the spins are new; the others are the leading
# terms of earlier work.  The package takes only the terms cubic in the spins from this
# paper, since other papers give the rest to higher orders, and selects them by their order,
# 3.5PN, as in `terms(Marsat2014.E, 7 / 2, 7 / 2)`.

# ## Domain
#
# The formulas below hold for circular orbits with both spins aligned or anti-aligned with
# ``\boldsymbol{\ell}``.  Section VI C explains that, beyond linear order in the spins, the
# separation and the frequency of a precessing orbit vary on the orbital timescale, and it
# leaves such orbits for future work.  Other papers supply the terms that the formulas
# omit.  Each body's quadrupole and octupole enter through its own constants ``κ`` and
# ``λ``, so the formulas hold for every kind of body.
#
# The paper works in harmonic coordinates (Section I), with the covariant supplementary
# condition and spins of conserved norm (Section III), so the domain names both.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isspinaligned(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ## The separation
#
# [Eq. (6.15)](@id Marsat2014.Eq_6_15) gives the leading spin corrections to the
# separation, which are the coefficients of the series for ``γ`` in Eq. (6.14) below.  The
# first is linear in the spins:
# ```math
# g_\mathrm{SO} = \frac{5}{3} S_\ell + δ Σ_\ell + \mathcal{O}(2) .
# ```
@variable gₛₒ = 5/3 * Sₗ + δ * Σₗ

# The second is quadratic in the spins:
# ```math
# g_\mathrm{SS} = S_\ell^2 \left(-\frac{κ_+}{2} - 1\right)
#   + S_\ell Σ_\ell \left(-\frac{δ κ_+}{2} - δ + \frac{κ_-}{2}\right)
#   + Σ_\ell^2 \left(\frac{δ κ_-}{4} - \frac{κ_+}{4}
#   + ν \left(\frac{κ_+}{2} + 1\right)\right) + \mathcal{O}(2) .
# ```
@variable gₛₛ =
    Sₗ^2 * (-κ₊/2 - 1) + Sₗ * Σₗ * (-δ * κ₊ / 2 - δ + κ₋/2) +
    Σₗ^2 * (δ * κ₋ / 4 - κ₊/4 + ν * (κ₊/2 + 1))

# The third, which is new, is cubic in the spins:
# ```math
# \begin{aligned}
# g_\mathrm{SSS} &= S_\ell^3 \left(-\frac{3 κ_+}{2} + λ_+ - 9\right)
#   + S_\ell^2 Σ_\ell \left(-\frac{5 δ κ_+}{2} + \frac{3 δ λ_+}{2} - 14 δ + 3 κ_-
#   - \frac{3 λ_-}{2}\right) \\
# &\quad + S_\ell Σ_\ell^2 \left(\frac{13 δ κ_-}{4} - \frac{3 δ λ_-}{2}
#   - \frac{13 κ_+}{4} + \frac{3 λ_+}{2} - 5
#   + ν \left(\frac{11 κ_+}{2} - 3 λ_+ + 29\right)\right) \\
# &\quad + Σ_\ell^3 \left(-\frac{5 δ κ_+}{4} + \frac{δ λ_+}{2} + \frac{5 κ_-}{4}
#   - \frac{λ_-}{2} + ν \left(δ κ_+ - \frac{δ λ_+}{2} + 5 δ - \frac{7 κ_-}{2}
#   + \frac{3 λ_-}{2}\right)\right) + \mathcal{O}(2) .
# \end{aligned}
# ```
@variable gₛₛₛ =
    Sₗ^3 * (-3κ₊/2 + λ₊ - 9) +
    Sₗ^2 * Σₗ * (-5δ * κ₊ / 2 + 3δ * λ₊ / 2 - 14δ + 3κ₋ - 3λ₋/2) +
    Sₗ * Σₗ^2 * (
        13δ * κ₋ / 4 - 3δ * λ₋ / 2 - 13κ₊/4 + 3λ₊/2 - 5 + ν * (11κ₊/2 - 3λ₊ + 29)
    ) +
    Σₗ^3 * (
        -5δ * κ₊ / 4 + δ * λ₊ / 2 + 5κ₋/4 - λ₋/2 +
        ν * (δ * κ₊ - δ * λ₊ / 2 + 5δ - 7κ₋/2 + 3λ₋/2)
    )

# [Eq. (6.14)](@id Marsat2014.Eq_6_14) gives ``γ`` in terms of ``x`` with these
# coefficients:
# ```math
# γ = x \left[1 + x g_\mathrm{NS} + x^{3/2} \frac{g_\mathrm{SO}}{G m^2}
#   + x^2 \frac{g_\mathrm{SS}}{G^2 m^4} + x^{7/2} \frac{g_\mathrm{SSS}}{G^3 m^6}
#   + \mathcal{O}(8)\right] .
# ```
# The paper does not give ``g_\mathrm{NS}``, so the code omits that term.
@pn_expression eq="6_14" γ =
    x * @pn_expansion(
        1 +
        x^(3/2) * gₛₒ / (G * m^2) +
        x^2 * gₛₛ / (G^2 * m^4) +
        x^(7/2) * gₛₛₛ / (G^3 * m^6)
    )

# ## The binding energy
#
# [Eq. (6.17)](@id Marsat2014.Eq_6_17) gives the leading spin corrections to the energy,
# which are the coefficients of the series in Eq. (6.16) below.  The first is linear in the
# spins:
# ```math
# e_\mathrm{SO} = \frac{14}{3} S_\ell + 2 δ Σ_\ell + \mathcal{O}(2) .
# ```
@variable eₛₒ = 14/3 * Sₗ + 2δ * Σₗ

# The second is quadratic in the spins:
# ```math
# e_\mathrm{SS} = S_\ell^2 \left(-κ_+ - 2\right)
#   + S_\ell Σ_\ell \left(-δ κ_+ - 2 δ + κ_-\right)
#   + Σ_\ell^2 \left(\frac{δ κ_-}{2} - \frac{κ_+}{2} + ν \left(κ_+ + 2\right)\right)
#   + \mathcal{O}(2) .
# ```
@variable eₛₛ =
    Sₗ^2 * (-κ₊ - 2) + Sₗ * Σₗ * (-δ * κ₊ - 2δ + κ₋) +
    Σₗ^2 * (δ * κ₋ / 2 - κ₊/2 + ν * (κ₊ + 2))

# The third, which is new, is cubic in the spins:
# ```math
# \begin{aligned}
# e_\mathrm{SSS} &= S_\ell^3 \left(2 κ_+ + 4 λ_+ - 20\right)
#   + S_\ell^2 Σ_\ell \left(2 δ κ_+ + 6 δ λ_+ - 32 δ + 4 κ_- - 6 λ_-\right) \\
# &\quad + S_\ell Σ_\ell^2 \left(5 δ κ_- - 6 δ λ_- - 5 κ_+ + 6 λ_+ - 12
#   + ν \left(-2 κ_+ - 12 λ_+ + 68\right)\right) \\
# &\quad + Σ_\ell^3 \left(-3 δ κ_+ + 2 δ λ_+ + 3 κ_- - 2 λ_-
#   + ν \left(-2 δ λ_+ + 12 δ - 6 κ_- + 6 λ_-\right)\right) + \mathcal{O}(2) .
# \end{aligned}
# ```
@variable eₛₛₛ =
    Sₗ^3 * (2κ₊ + 4λ₊ - 20) + Sₗ^2 * Σₗ * (2δ * κ₊ + 6δ * λ₊ - 32δ + 4κ₋ - 6λ₋) +
    Sₗ * Σₗ^2 * (5δ * κ₋ - 6δ * λ₋ - 5κ₊ + 6λ₊ - 12 + ν * (-2κ₊ - 12λ₊ + 68)) +
    Σₗ^3 * (-3δ * κ₊ + 2δ * λ₊ + 3κ₋ - 2λ₋ + ν * (-2δ * λ₊ + 12δ - 6κ₋ + 6λ₋))

# [Eq. (6.16)](@id Marsat2014.Eq_6_16) gives the energy of circular orbits with these
# coefficients:
# ```math
# E = -\frac{1}{2} m ν c^2 x \left[1 + x e_\mathrm{NS}
#   + x^{3/2} \frac{e_\mathrm{SO}}{G m^2} + x^2 \frac{e_\mathrm{SS}}{G^2 m^4}
#   + x^{7/2} \frac{e_\mathrm{SSS}}{G^3 m^6} + \mathcal{O}(8)\right] .
# ```
# The paper does not give ``e_\mathrm{NS}`` either, so the code omits that term.
@pn_expression eq="6_16" E =
    -1/2 * m * ν * c^2 * x * @pn_expansion(
        1 +
        x^(3/2) * eₛₒ / (G * m^2) +
        x^2 * eₛₛ / (G^2 * m^4) +
        x^(7/2) * eₛₛₛ / (G^3 * m^6)
    )

# ## The energy flux
#
# [Eq. (6.19)](@id Marsat2014.Eq_6_19) gives the leading spin corrections to the energy
# flux, which are the coefficients of the series in Eq. (6.18) below.  The first is linear
# in the spins:
# ```math
# f_\mathrm{SO} = -4 S_\ell - \frac{5}{4} δ Σ_\ell + \mathcal{O}(2) .
# ```
@variable fₛₒ = -4Sₗ - 5/4 * δ * Σₗ

# The second is quadratic in the spins:
# ```math
# \begin{aligned}
# f_\mathrm{SS} &= S_\ell^2 \left(2 κ_+ + 4\right)
#   + S_\ell Σ_\ell \left(2 δ κ_+ + 4 δ - 2 κ_-\right) \\
# &\quad + Σ_\ell^2 \left(-δ κ_- + κ_+ + \frac{1}{16}
#   + ν \left(-2 κ_+ - 4\right)\right) + \mathcal{O}(2) .
# \end{aligned}
# ```
@variable fₛₛ =
    Sₗ^2 * (2κ₊ + 4) + Sₗ * Σₗ * (2δ * κ₊ + 4δ - 2κ₋) +
    Σₗ^2 * (-δ * κ₋ + κ₊ + 1/16 + ν * (-2κ₊ - 4))

# The third, which is new, is cubic in the spins:
# ```math
# \begin{aligned}
# f_\mathrm{SSS} &= S_\ell^3 \left(-\frac{16 κ_+}{3} - 4 λ_+ + \frac{40}{3}\right)
#   + S_\ell^2 Σ_\ell \left(-\frac{35 δ κ_+}{6} - 6 δ λ_+ + \frac{73 δ}{3}
#   - \frac{3 κ_-}{4} + 6 λ_-\right) \\
# &\quad + S_\ell Σ_\ell^2 \left(-\frac{35 δ κ_-}{12} + 6 δ λ_- + \frac{35 κ_+}{12}
#   - 6 λ_+ + \frac{32}{3} + ν \left(\frac{22 κ_+}{3} + 12 λ_+
#   - \frac{172}{3}\right)\right) \\
# &\quad + Σ_\ell^3 \left(\frac{67 δ κ_+}{24} - 2 δ λ_+ - \frac{δ}{8} - \frac{67 κ_-}{24}
#   + 2 λ_- + ν \left(\frac{δ κ_+}{2} + 2 δ λ_+ - 11 δ + \frac{61 κ_-}{12}
#   - 6 λ_-\right)\right) \\
# &\quad + \mathcal{O}(2) .
# \end{aligned}
# ```
@variable fₛₛₛ =
    Sₗ^3 * (-16κ₊/3 - 4λ₊ + 40/3) +
    Sₗ^2 * Σₗ * (-35δ * κ₊ / 6 - 6δ * λ₊ + 73δ/3 - 3κ₋/4 + 6λ₋) +
    Sₗ * Σₗ^2 * (
        -35δ * κ₋ / 12 + 6δ * λ₋ + 35κ₊/12 - 6λ₊ + 32/3 + ν * (22κ₊/3 + 12λ₊ - 172/3)
    ) +
    Σₗ^3 * (
        67δ * κ₊ / 24 - 2δ * λ₊ - δ/8 - 67κ₋/24 + 2λ₋ +
        ν * (δ * κ₊ / 2 + 2δ * λ₊ - 11δ + 61κ₋/12 - 6λ₋)
    )

# [Eq. (6.18)](@id Marsat2014.Eq_6_18) gives the energy flux with these coefficients, and
# the paper prints it without the plus sign in front of the remainder:
# ```math
# \mathcal{F} = \frac{32 ν^2}{5G} c^5 x^5 \left[1 + x f_\mathrm{NS}
#   + x^{3/2} \frac{f_\mathrm{SO}}{G m^2} + x^2 \frac{f_\mathrm{SS}}{G^2 m^4}
#   + x^{7/2} \frac{f_\mathrm{SSS}}{G^3 m^6} \mathcal{O}(8)\right] .
# ```
# Nor does the paper give ``f_\mathrm{NS}``, so the code omits that term as well.
@pn_expression eq="6_18" ℱ =
    32ν^2 / 5G * c^5 * x^5 * @pn_expansion(
        1 +
        x^(3/2) * fₛₒ / (G * m^2) +
        x^2 * fₛₛ / (G^2 * m^4) +
        x^(7/2) * fₛₛₛ / (G^3 * m^6)
    )

#-
end # module Marsat2014

@testitem "Marsat (2014) upholds the contract of a reference module" setup = [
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
    # constants `κ` and `λ` of a black hole are 1, so `κ₋` and `λ₋` vanish except on the
    # binaries with a neutron star, `with_star` and `two_stars`.
    using PostNewtonian: check_reference, Marsat2014
    using .ReferenceSamples: aligned_spins, equal_masses, with_star, two_stars
    using .ReferenceSamples: precessing, eccentric_aligned, harmonic, adm, canonical

    @test isempty(
        check_reference(
            Marsat2014,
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
