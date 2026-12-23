# # Vines et al. (2011)
#
# [VinesEtAl2011](@Citet) compute the effects of quadrupolar tides on the motion of a
# compact binary and on its gravitational waves to first post-Newtonian order, for stars
# whose quadrupoles are induced adiabatically by the tidal field.  This page transcribes two
# of their results for circular orbits, the binding energy and the energy flux, from
# arXiv:1101.1673v1, which is the only version on arXiv.  The tidal terms of both are of
# 5PN and 6PN order.

@formulas module VinesEtAl2011

# ## Notation
#
# The paper sets ``G = 1``, keeps ``c``, and counts orders by powers of ``1/c^2``, as
# Section I C explains.  Section III writes the energy flux as ``\dot{E}``, the rate of
# change of the binary's energy, as in Eq. (3.1), so it is the negative of the package's
# flux `ℱ`.
#
# Section II takes body 1 to be a point mass and body 2 a deformable star, with conserved
# rest masses ``M_1`` and ``M_2``, and Eq. (2.1) defines
# ```math
# M = M_1 + M_2 , \quad χ_1 = M_1/M , \quad χ_2 = M_2/M , \quad μ = η M = χ_1 χ_2 M .
# ```
# The paper's ``χ_1`` and ``χ_2`` are mass fractions, not spins, and its ``η`` is the
# package's `ν`.
import PostNewtonian: M₁, M₂, M, μ, ν as η
@variable χ₁ = M₁ / M
@variable χ₂ = M₂ / M

# Eq. (2.2a) gives the quadrupole of body 2 as ``Q_2^{ij} = λ G_2^{ij}``, where
# ``G_2^{ij}`` is the tidal moment that body 2 feels.  Footnote 3 relates the tidal
# deformability ``λ`` to the Love number ``k_2`` and the areal radius ``R`` of the star by
# ``λ = 2 k_2 R^5 / 3``.  The package's dimensionless deformability is
# ``Λ_2 = \frac{2}{3} k_2 \bigl(c^2 R / (G M_2)\bigr)^5``, so ``λ = Λ_2 (M_2/c^2)^5`` when
# ``G = 1``.  The ``Λ = (3χ_1/2χ_2) λ`` defined below Eq. (2.3) is a different quantity,
# which this page does not use.
import PostNewtonian: Λ₂

# The paper's tidal deformability ``λ`` is not the package's spin-induced octupole `λ₂`.
@variable λ = Λ₂ * (M₂ / c^2)^5

# Eq. (2.8) describes circular orbits of frequency ``ω``, and Eq. (2.10) defines
# ``x \equiv (M ω)^{2/3}/c^2``.  The package defines `Ω`, and with it `x`, from half the
# frequency of the (2,2) mode.  That differs from ``ω`` only at 4PN, beyond the accuracy of
# this paper.
import PostNewtonian: Ω as ω, x

# [Eq. (2.10)](@id VinesEtAl2011.Eq_2_10) defines ``x`` together with the dimensionless
# tidal parameter ``\hat{λ}``:
# ```math
# \hat{λ} \equiv \frac{λ ω^{10/3}}{M^{5/3}} , \qquad x \equiv \frac{(M ω)^{2/3}}{c^2} .
# ```
# With the package's `Λ₂`, ``\hat{λ} = Λ_2 χ_2^5 x^5``, which is of order ``1/c^{10}``.  The
# paper counts the powers of ``λ`` separately from those of ``1/c``, but here ``\hat{λ}`` is
# counted as ``1/c^{10}``, so that the tidal terms of each series are its terms at 5PN and
# 6PN.  The paper's ``\hat{λ}`` is not the package's unit vector `λ̂`.
@variable eq="2_10" λ̂::PNExpansionVariable{10} = λ * ω^(10/3) / M^(5/3)

# ## Domain
#
# The results hold for circular orbits and for quadrupoles that the tidal field induces
# adiabatically.  They include the mass quadrupole of each star but not its current
# quadrupole, whose terms begin at 6PN.  Their terms do not depend on the spins, so they
# hold for spinning binaries as well, and other papers supply the terms that do.  A black
# hole has no tidal deformability, so they hold for every kind of body.
#
# The paper's coordinates are harmonic (Section II), but the energy and the flux are
# functions of the orbital frequency ``ω`` alone, and the paper calls the energy
# gauge-invariant, so the domain names no coordinates.  Nothing here involves the spins, so
# the domain names no spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The binding energy
#
# [Eq. (2.11)](@id VinesEtAl2011.Eq_2_11) gives the energy as a function of the orbital
# frequency:
# ```math
# E(ω) = μ (M ω)^{2/3} \bigg[-\frac{1}{2} + \frac{9 χ_1}{2 χ_2} \hat{λ} + \frac{9 + η}{24} x
#   + \frac{11 χ_1}{4 χ_2} (3 + 2 χ_2 + 3 χ_2^2) x \hat{λ}\bigg] + O(c^{-4}) + O(λ^2) .
# ```
@pn_expression eq="2_11" E =
    μ * (M * ω)^(2/3) * @pn_expansion(
        -1/2 +
        9χ₁/(2χ₂) * λ̂ +
        (9 + η)/24 * x +
        11χ₁/(4χ₂) * (3 + 2χ₂ + 3χ₂^2)x * λ̂
    )

# Section II opens with the remark that the results extend to two deformable bodies by the
# exchange of the labels, because they are linear in the quadrupole.  For a binary of two
# deformable bodies, the energy therefore gains the tidal terms of ``E``, its terms at 5PN
# and 6PN, with the labels exchanged:
# ```math
# E_{12}(ω) = E(ω) + \bigl[\text{tidal terms of } E(ω)\bigr]_{1 \leftrightarrow 2} .
# ```
@pn_expression E₁₂ = @pn_expansion(E + terms(E(swapped(binary)), 5, 6))

# ## The energy flux
#
# [Eq. (3.7)](@id VinesEtAl2011.Eq_3_7) gives the flux for circular orbits, and the
# published version numbers it (3.6):
# ```math
# \begin{aligned}
# \dot{E}(ω) = {} & -\frac{32}{5} η^2 x^{\,5/2} \bigg[1
#   - \left(\frac{1247}{336} + \frac{35 η}{12}\right) x + \frac{6 (3 - 2 χ_2)}{χ_2} \hat{λ}
#   + \frac{1}{28 χ_2} \left(-704 - 1803 χ_2 + 4501 χ_2^2 - 2170 χ_2^3\right) x \hat{λ} \\
# & + O(c^{-3}) + O(λ^2)\bigg] .
# \end{aligned}
# ```
# As printed, the factor in front is a pure number, although a flux has the dimension of
# ``c^5`` when ``G = 1``.  The code has ``-\frac{32}{5} η^2 c^5 x^5`` instead, the negative
# of the Newtonian flux that [Blanchet2013](@citet) prints, which the paper's own phase,
# Eq. (3.9), and its ``\mathcal{F}^\text{T4}``, Eq. (3.13), also require.
@pn_expression eq="3_7" Ė =
    -32/5 * η^2 * c^5 * x^5 * @pn_expansion(  # corrected: printed x^(5/2)
        1 -
        (1247/336 + 35η/12)x +
        6(3 - 2χ₂)/χ₂ * λ̂ +
        1/(28χ₂) * (-704 - 1803χ₂ + 4501χ₂^2 - 2170χ₂^3)x * λ̂
    )

# The tidal terms of body 1 follow from the same exchange of labels, as Section II says and
# as Eq. (3.13) writes with ``+ (1 \leftrightarrow 2)``:
# ```math
# \dot{E}_{12}(ω) = \dot{E}(ω)
#   + \bigl[\text{tidal terms of } \dot{E}(ω)\bigr]_{1 \leftrightarrow 2} .
# ```
@pn_expression Ė₁₂ = @pn_expansion(Ė + terms(Ė(swapped(binary)), 5, 6))

#-
end # module VinesEtAl2011

@testitem "Vines et al. (2011) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit without eccentricity, with any spins and any bodies, and
    # doesn't require a particular convention, so precessing binaries and a sample in ADM
    # coordinates are inside, and an eccentric binary is outside.  A black hole has `Λ = 0`,
    # so the tidal terms vanish except on the binaries with a neutron star: body 2 of
    # `with_star`, and both bodies of `two_stars`.
    using PostNewtonian: check_reference, VinesEtAl2011
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, with_star, two_stars
    using .ReferenceSamples: eccentric, harmonic, adm

    @test isempty(
        check_reference(
            VinesEtAl2011,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            with_star => harmonic,
            two_stars => harmonic,
            two_stars => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
