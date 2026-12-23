# # Faye et al. (2014)
#
# [FayeEtAl2014](@Citet) compute the nonlinear interactions of the multipole moments of a
# source through 3.5PN and the mass octupole moment of a compact binary without spins at
# 3PN.  With these they complete the (3,3) and (3,1) modes of the waveform at 3.5PN.  This
# page transcribes those two modes for quasicircular orbits, Eqs. (4.18) of
# arXiv:1409.3546v2.

@formulas module FayeEtAl2014

# ## Notation
#
# Footnote 9 defines the total mass ``m = m_1 + m_2``, the fractions ``X_A = m_A / m``, the
# symmetric mass ratio ``ν = X_1 X_2``, and the relative difference of the masses
# ``Δ = X_1 - X_2``, which is the package's `δ`.
import PostNewtonian: δ as Δ, ν

# Appendix C writes the strain as ``h \equiv h_+ - \mathrm{i} h_\times``, and Eq. (C7)
# expands it in spin-weighted spherical harmonics as
# ``h = \sum_{\ell, m} h_{\ell, m} Y^{\ell, m}_{-2}``, with the conventions of
# [BlanchetEtAl2008](@citet) and [FayeEtAl2012a](@citet).  Fig. 1 of the latter shows that
# the first vector of its basis of polarizations points toward the ascending node, so this
# strain is the negative of the package's.  Its footnote 5 notes the same difference of
# sign from [Kidder2007](@citet), whose modes have the package's sign.  Eq. (4.15) factors
# each mode as
# ```math
# h_{\ell, m} = \frac{2 G m ν x}{R c^2} \sqrt{\frac{16π}{5}} \, H_{\ell, m} \,
#   \mathrm{e}^{-\mathrm{i} m ψ} ,
# ```
# where ``R`` is the distance to the source.  This page gives the dimensionless
# ``H_{\ell, m}``, which the code writes as `H[ℓ, m]`, and the package applies the factor in
# front, the phase, and the sign where it assembles the strain.  The paper counts the order
# of a term from that factor, so the term in ``x^{1/2}`` is of order 0.5PN and the term in
# ``x^{7/2}`` of order 3.5PN, and the series below are counted in the same way.  The paper
# writes ``m`` both for the total mass and for the second index of a mode.  The code below
# never names the mass, so the index keeps its name.
#
# Footnote 9 also defines the separation ``\mathbf{x} = \mathbf{y}_1 - \mathbf{y}_2``, which
# points from body 2 to body 1, and ``\mathbf{n} = \mathbf{x}/r``.  Fig. 1 and Section III
# of [FayeEtAl2012a](@citet) take the orbital phase as the azimuthal angle of
# ``\mathbf{n}`` in the frame of the source, so the phase is measured to body 1, from the
# first axis of that frame, which is also the origin of the observer's azimuth.  Below
# Eq. (4.15) the paper defines ``x = (G m ω / c^3)^{2/3}`` from the orbital frequency
# ``ω``.  Eq. (4.16) defines the phase in which the modes are expanded,
# ```math
# ψ = φ - \frac{2 G M ω}{c^3} \ln\left(\frac{ω}{ω_0}\right) ,
# ```
# where ``φ = \int ω \, \mathrm{d}t`` is the orbital phase, ``M`` is the ADM mass of the
# binary, and Eq. (4.17) fixes the constant ``ω_0``.  Below that equation the paper writes
# ``γ_\text{E}`` for Euler's constant, which the code writes as `γₑ`.  The package's `Φ` is
# this ``ψ``, and its `x` is defined from half the frequency of the (2,2) mode, which
# differs from ``ω`` only at 4PN, beyond the terms of this paper.
import PostNewtonian: x

# ## Domain
#
# The modes of Eqs. (4.18) hold for orbits without eccentricity.  They are the part of each
# mode that does not depend on the spins, so they hold with the spins in any direction, and
# other papers supply the terms that do.
#
# Section IV B notes that the gauge constants disappear from these modes, which are
# gauge-invariant, and the modes do not involve the spins, so the domain names neither
# coordinates nor spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The (3,3) and (3,1) modes
#
# Below Eqs. (4.18), the paper says that they extend Eqs. (9.4d) and (9.4f) of
# [BlanchetEtAl2008](@citet) by half an order, so only the terms in ``x^{7/2}`` are new.
# [Eq. (4.18a)](@id FayeEtAl2014.Eq_4_18a) gives the (3,3) mode through 3.5PN:
# ```math
# \begin{aligned}
# H_{3,3} &= -\frac{3}{4} \mathrm{i} \sqrt{\frac{15}{14}} \, Δ \bigg[x^{1/2}
#   + x^{3/2} \biggl(-4 + 2 ν\biggr)
#   + x^2 \left(3 π + \mathrm{i} \Bigl[-\frac{21}{5} + 6 \ln (3/2)\Bigr]\right) \\
# &+ x^{5/2} \left(\frac{123}{110} - \frac{1838 ν}{165} + \frac{887 ν^2}{330}\right)
#   + x^3 \bigg(-12 π + \frac{9 π ν}{2} \\
# & \qquad + \mathrm{i} \Bigl[\frac{84}{5} - 24 \ln \left(3/2\right)
#   + ν \Bigl(-\frac{48103}{1215} + 9 \ln \left(3/2\right)\Bigr)\Bigr]\bigg) \\
# &+ x^{7/2} \biggl(\frac{19388147}{280280} + \frac{492}{35} \ln \left(3/2\right)
#   - 18 \ln^2 (3/2) - \frac{78}{7} γ_\text{E} + \frac{3}{2} π^2
#   + 6 \mathrm{i} π \Big[-\frac{41}{35} + 3 \ln (3/2)\Big] \\
# & \qquad + \frac{ν}{8} \Big[-\frac{7055}{429} + \frac{41}{8} π^2\Big]
#   - \frac{318841}{17160} ν^2 + \frac{8237}{2860} ν^3
#   - \frac{39}{7} \ln (16 x)\biggr)\bigg] \\
# &+ \mathcal{O}\left(\frac{1}{c^8}\right) .
# \end{aligned}
# ```
@pn_expression eq="4_18a" H[3, 3] =
    -3/4 * im * √(15/14) * Δ * @pn_expansion(
        x^(1/2) +
        x^(3/2) * (-4 + 2ν) +
        x^2 * (3π + im * (-21/5 + 6ln(3/2))) +
        x^(5/2) * (123/110 - 1838ν/165 + 887ν^2/330) +
        x^3 * (
            -12π + 9π * ν / 2 +
            im * (84/5 - 24ln(3/2) + ν * (-48103/1215 + 9ln(3/2)))
        ) +
        x^(7/2) * (
            19388147/280280 + 492/35 * ln(3/2) - 18ln(3/2)^2 - 78/7 * γₑ + 3/2 * π^2 +
            6im * π * (-41/35 + 3ln(3/2)) +
            ν/8 * (-7055/429 + 41/8 * π^2) - 318841/17160 * ν^2 + 8237/2860 * ν^3 -
            39/7 * ln(16x)
        )
    )

# [Eq. (4.18b)](@id FayeEtAl2014.Eq_4_18b) gives the (3,1) mode through 3.5PN:
# ```math
# \begin{aligned}
# H_{3,1} &= \frac{\mathrm{i} \, Δ}{12 \sqrt{14}} \bigg[x^{1/2}
#   + x^{3/2} \left(-\frac{8}{3} - \frac{2 ν}{3}\right)
#   + x^2 \left(π + \mathrm{i} \Big[-\frac{7}{5} - 2 \ln 2\Big]\right) \\
# &+ x^{5/2} \left(\frac{607}{198} - \frac{136 ν}{99} - \frac{247 ν^2}{198}\right)
#   + x^3 \bigg(-\frac{8 π}{3} - \frac{7 π ν}{6} \\
# & \qquad + \mathrm{i} \Big[\frac{56}{15} + \frac{16 \ln 2}{3}
#   + ν \Big(-\frac{1}{15} + \frac{7 \ln 2}{3}\Big)\Big]\bigg) \\
# &+ x^{7/2} \biggl(\frac{10753397}{1513512} - 2 \ln 2 \Big[\frac{212}{105} + \ln 2\Big]
#   - \frac{26}{21} γ_\text{E} + \frac{π^2}{6}
#   - 2 \mathrm{i} π \Big[\frac{41}{105} + \ln 2\Big] \\
# & \qquad + \frac{ν}{8} \bigg(-\frac{1738843}{19305} + \frac{41}{8} π^2\bigg)
#   + \frac{327059}{30888} ν^2 - \frac{17525}{15444} ν^3
#   - \frac{13}{21} \ln x\biggr)\bigg] \\
# &+ \mathcal{O}\left(\frac{1}{c^8}\right) .
# \end{aligned}
# ```
@pn_expression eq="4_18b" H[3, 1] =
    im * Δ / (12√14) * @pn_expansion(
        x^(1/2) +
        x^(3/2) * (-8/3 - 2ν/3) +
        x^2 * (π + im * (-7/5 - 2ln(2))) +
        x^(5/2) * (607/198 - 136ν/99 - 247ν^2/198) +
        x^3 * (
            -8π/3 - 7π * ν / 6 +
            im * (56/15 + 16ln(2)/3 + ν * (-1/15 + 7ln(2)/3))
        ) +
        x^(7/2) * (
            10753397/1513512 - 2ln(2) * (212/105 + ln(2)) - 26/21 * γₑ + π^2/6 -
            2im * π * (41/105 + ln(2)) +
            ν/8 * (-1738843/19305 + 41/8 * π^2) + 327059/30888 * ν^2 -
            17525/15444 * ν^3 - 13/21 * ln(x)
        )
    )

# ## The other modes
#
# These terms do not depend on the spins, so they are the terms of a binary without spins,
# whose orbit stays in one plane.  For such an orbit,
# [Eq. (3.13)](@ref FayeEtAl2012a.Eq_3_13) of [FayeEtAl2012a](@citet) relates each mode to
# the complex conjugate of the mode with the opposite ``m``.  The factor in front of
# ``H_{\ell, m}`` in Eq. (4.15) is real, so the relation holds for ``H_{\ell, m}`` as well:
# ```math
# H_{\ell, m} = (-1)^\ell \, \overline{H}_{\ell,-m} .
# ```
# It gives the modes with ``m < 0``.  The paper gives no other mode, and it notes below
# Eqs. (4.18) that the (3,2) and (3,0) modes cannot yet be computed at 3.5PN, so this page
# adds nothing to the other modes.
## This generic expression provides values for all members not given explicitly above.
@pn_expression H[ℓ, m] = m < 0 ? @pn_expansion((-1)^ℓ * conj(H[ℓ, -m])) : 0

#-
end # module FayeEtAl2014

@testitem "Faye et al. (2014) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The terms of the (3,3) and (3,1) modes that don't depend on the spins hold for orbits
    # without eccentricity, with spins in any direction, and the domain doesn't require a
    # particular convention, so precessing binaries and a sample in ADM coordinates are
    # inside, and an eccentric binary is outside.  The modes are evaluated through `ℓ = 8`.
    using PostNewtonian: check_reference, FayeEtAl2014
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            FayeEtAl2014,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
