# # Bini et al. (2020b)
#
# [BiniEtAl2020b](@Citet) compute the conservative dynamics of a compact binary at 5PN and
# 5.5PN and express it through the potentials of the effective-one-body (EOB) formalism.
# This page transcribes two coefficients of the potential ``A`` from arXiv:2003.11891v1:
# the constant part of the nonlocal 5PN coefficient, from Table IV, and the 5.5PN
# coefficient, from Eq. (12.14).  They give the value of one of the constants that
# [BiniDamour2013b](@citet) left undetermined, ``a_{6.5}^{c1}``, which is zero, and the
# nonlocal part of another, ``a_6^{c1}``.

@formulas module BiniEtAl2020b

# ## Notation
#
# The introduction defines the symmetric mass ratio ``ν = m_1 m_2 / (m_1 + m_2)^2``.  It is
# the only property of the bodies on which the coefficients of this page depend.
import PostNewtonian: ν

# The text above Eq. (2.21) introduces the potentials ``A(u)``, ``\bar{D}(u)``, and
# ``Q(u, p_r)`` of the EOB formalism, as functions of
# ``u \equiv G M / (c^2 r^{\mathrm{phys}})``, where ``M = m_1 + m_2`` and
# ``r^{\mathrm{phys}}`` is the EOB radial coordinate.  The terms of ``\bar{D}`` and ``Q``
# are multiplied by powers of the radial momentum ``p_r``, which vanishes on circular
# orbits.  Of the coefficients of ``A``, the package needs only the two that give the
# constants of [BiniDamour2013b](@citet), so this page types only those.
#
# Table IV writes ``γ`` for Euler's constant, as the caption of Table V says, and the code
# writes `γₑ`.  A name in Julia cannot contain a period or a comma, so ``A_{6.5}`` is `A₆₅`,
# as Eq. (12.9) prints it, and ``a_6^{\mathrm{nl,c}}`` is `a₆ⁿˡᶜ`.

# ## Domain
#
# The paper finds these coefficients by matching averages over ellipticlike bound orbits
# (Sections II and XII), so they hold for bound orbits.  They omit the terms that depend on
# the spins or on the deformations of the bodies, which other papers supply.
#
# Section II computes the nonlocal part of the action in harmonic coordinates, as the
# introduction says, so the domain names them.  The coefficients do not involve the spins,
# so the domain names no spin variables.
iscompatible(binary, approximation) = isbound(binary) && isharmonic(approximation)

# ## The nonlocal part of the 5PN coefficient
#
# Eq. (2.22) writes the nonlocal part of ``A`` at 4PN and 5PN as
# ``δA = a_5^{\mathrm{nonloc}} u^5 + a_6^{\mathrm{nonloc}} u^6``, and the text below it
# separates each coefficient into a constant and a logarithm, as in
# ``a_5^{\mathrm{nonloc}} = a_5^{\mathrm{nl,c}} + a_5^{\mathrm{nl,ln}} \ln(u)``.  The
# caption of Table IV says that its coefficients belong to the nonlocal part defined with
# the scale ``r_{12}^h``, the separation in harmonic coordinates, and that the table omits
# the label ``h``.  The division of the dynamics into local and nonlocal parts depends on
# that scale (Section II), so a local part that is added to these coefficients must be
# defined with the same scale.  Table IV gives the constant part of
# ``a_6^{\mathrm{nonloc}}``:
# ```math
# \begin{aligned}
# a_6^{\mathrm{nl,c}} = {} & \left(-\frac{128}{5} - \frac{14008}{105} γ
#   - \frac{31736}{105} \ln(2) + \frac{243}{7} \ln(3)\right) ν \\
# &+ \left(\frac{64}{5} - \frac{288}{5} γ + \frac{928}{35} \ln(2)
#   - \frac{972}{7} \ln(3)\right) ν^2 .
# \end{aligned}
# ```
@variable a₆ⁿˡᶜ =
    (-128/5 - 14008/105 * γₑ - 31736/105 * ln(2) + 243/7 * ln(3))ν +
    (64/5 - 288/5 * γₑ + 928/35 * ln(2) - 972/7 * ln(3))ν^2

# Eq. (73) of [BiniDamour2013b](@citet) writes the 5PN term of the whole potential as
# ``ν (a_6^c(ν) + a_6^{\ln}(ν) \ln(u)) u^6``, and the text below it defines ``a_6^{c1}`` by
# ``a_6^c(ν) = a_6^c(0) + ν a_6^{c1}(ν)``.  The constant part of the coefficient of ``u^6``
# is therefore ``ν a_6^c(0) + ν^2 a_6^{c1}(ν)``, in which ``a_6^c(0)`` does not depend on
# ``ν``.  The nonlocal part of ``a_6^{c1}``, which this page writes
# ``a_6^{\mathrm{nl},c1}``, is then the coefficient of ``ν^2`` in Table IV:
# ```math
# a_6^{\mathrm{nl},c1} = \frac{64}{5} - \frac{288}{5} γ + \frac{928}{35} \ln(2)
#   - \frac{972}{7} \ln(3) .
# ```
@variable a₆ⁿˡᶜ¹ = 64/5 - 288/5 * γₑ + 928/35 * ln(2) - 972/7 * ln(3)

# The introduction says that the paper leaves undetermined the coefficient ``a_6^{ν^2}`` of
# ``ν^2`` in the local part of ``a_6``, and the page of [PortoRiva2026](@citet) gives the
# local part of ``a_6^{c1}``.  Table VII gives the local coefficients of the "f-route" of
# Section IX, whose scale is ``f r_{12}^h``.  Eq. (8.22) relates them to those of the
# "h-route", whose scale is that of Table IV, by
# ``a_6^{\mathrm{loc,f}} = a_6^{\mathrm{loc,h}} - Δ^{\mathrm{f}} a_6``, and Eq. (8.21)
# gives ``Δ^{\mathrm{f}} a_6 = \frac{128}{5} ν (c_2 + c_3)``.  The parameters ``c_i`` of
# ``f`` are proportional to ``ν`` (Section II), so the two routes differ only in
# ``a_6^{ν^2}``, and they agree when ``c_2 + c_3 = 0``, as for the values of Eq. (8.24).
# [BiniEtAl2020d](@Citet), in their section on the flexibility factor, show that the total
# Hamiltonian, and with it the total scattering angle, depends on the local coefficient
# only through ``a_6^{\mathrm{loc,f}} + Δ^{\mathrm{f}} a_6 = a_6^{\mathrm{loc,h}}``, and
# they adopt values of ``c_i`` for which ``c_2 + c_3 = 0``.  A local coefficient found by
# matching a total scattering angle, as [PortoRiva2026](@citet) find theirs, is therefore
# the coefficient of the h-route, and it belongs to the same division as Table IV.

# ## The 5.5PN coefficient
#
# Eq. (12.9) writes the 5.5PN part of the squared effective Hamiltonian as a series in
# powers of ``p_r^2``.  At leading order, Eq. (2.21) shows that its term without ``p_r``,
# ``A_{65} u^{13/2}``, is the 5.5PN term of ``A``.  The first line of
# [Eq. (12.14)](@id BiniEtAl2020b.Eq_12_14) gives its coefficient:
# ```math
# A_{6.5} = ν \frac{13696}{525} π .
# ```
# The other four lines give the coefficients of the terms with ``p_r``.  The text below it
# notes that the whole 5.5PN action is proportional to ``ν``.
@variable eq="12_14" A₆₅ = ν * 13696/525 * π

# Eq. (73) of [BiniDamour2013b](@citet) writes the same term as ``ν a_{6.5}(ν) u^{13/2}``,
# and the text below it defines ``a_{6.5}^{c1}`` by
# ``a_{6.5}(ν) = a_{6.5}^c(0) + ν a_{6.5}^{c1}(ν)``.  Since ``A_{6.5}`` is ``ν`` times a
# number,
# ```math
# a_{6.5}(ν) = \frac{A_{6.5}}{ν} = \frac{13696}{525} π = a_{6.5}^c(0) ,
# \qquad a_{6.5}^{c1} = 0 .
# ```
@variable a₆₅ᶜ¹ = 0

#-
end # module BiniEtAl2020b

@testitem "Bini et al. (2020b) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits bound orbits in harmonic coordinates, so precessing binaries are
    # inside, and an unbound binary and ADM coordinates are outside.  The eccentric binary
    # of the samples is bound, but it doesn't store the masses, so it isn't a sample.
    using PostNewtonian: check_reference, BiniEtAl2020b
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, unbound
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            BiniEtAl2020b,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(unbound => harmonic, aligned_spins => adm),
        ),
    )
end
