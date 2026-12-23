# # Bini and Damour (2013b)
#
# [BiniDamour2013b](@Citet) use analytical calculations of the gravitational self-force to
# compute, through 6PN, the part of the two-body interaction potential that is linear in the
# symmetric mass ratio.  From it they derive the binding energy of a circular orbit through
# 6PN, in which four functions of the symmetric mass ratio remain undetermined.  This page
# transcribes that binding energy, Eqs. (6) and (74) of arXiv:1312.2503v2, from which the
# package takes the terms at 5PN, 5.5PN, and 6PN.

@formulas module BiniDamour2013b

# ## Notation
#
# The introduction defines the total mass ``M := m_1 + m_2``, the reduced mass
# ``μ = m_1 m_2 / M``, and the symmetric mass ratio ``ν := μ / M``.
import PostNewtonian: μ, ν

# The text above Eq. (6) defines the binding energy ``E_B = H^\mathrm{tot} - M c^2`` of a
# circular orbit, the binary's total energy less its rest energy, and the frequency
# parameter ``x := (G M Ω / c^3)^{2/3}``, where ``Ω`` is the orbital frequency.  This
# binding energy is that of the conservative dynamics.  The package's `x` is defined from
# half the frequency of the (2,2) mode, which differs from the orbital frequency at 4PN.
# [Trestini2025](@citet) showed that the binding energy that enters the balance of energy,
# as a function of the package's `x`, has the same form through 4.5PN as the conservative
# energy has as a function of the orbital frequency.  Whether the same holds at 5PN and
# beyond, where the package uses this page, is not known.
import PostNewtonian: x

# The text above Eqs. (63) writes ``γ`` for Euler's constant, which the code writes as
# `γₑ`.  A name in Julia cannot contain a period, so a subscript such as ``6.5`` loses its
# period: ``a_{6.5}^{c1}`` is `a₆₅ᶜ¹`, and ``e_\mathrm{5.5PN}`` is `e₅₅ₚₙ`.

# ## Domain
#
# The binding energy of this page holds for orbits without eccentricity.  It omits the terms
# that depend on the spins or on the deformations of the bodies, which other papers supply.
#
# The energy follows from the potential ``A(u;ν)``, which Section I calls gauge-invariant,
# and it does not involve the spins, so the domain names neither coordinates nor spin
# variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The undetermined functions
#
# Eq. (73) writes the radial potential of the effective-one-body formalism through 6PN.
# Four of its coefficients at 5PN, 5.5PN, and 6PN are known only to linear order in ``ν``,
# and the text below Eq. (73) writes each as its value at ``ν = 0`` plus ``ν`` times a
# function of ``ν``.  The four functions are left undetermined and may depend on ``ν`` in
# any way.
#
# Later work has found three of the four, one of them in two prescriptions between which
# the literature has not yet decided.  The page of [BiniEtAl2020b](@citet) gives
# ``a_{6.5}^{c1} = 0`` and the nonlocal part of ``a_6^{c1}``, that of
# [BiniEtAl2020c](@citet) gives ``a_7^{\ln 1}``, and that of [PortoRiva2026](@citet) gives
# the local part of ``a_6^{c1}`` in both prescriptions.  The fourth, ``a_7^{c1}``, is still
# unknown.
#
# Each function is declared below the relation that introduces it, with no formula.  The
# relations themselves are not typed, because their first terms are coefficients of the
# potential, which the package does not use.
# ```math
# a_6^c(ν) = a_6^c(0) + ν a_6^{c1}(ν) .
# ```
@variable a₆ᶜ¹

# ```math
# a_{6.5}(ν) = a_{6.5}^c(0) + ν a_{6.5}^{c1}(ν) .
# ```
@variable a₆₅ᶜ¹

# ```math
# a_7^c(ν) = a_7^c(0) + ν a_7^{c1}(ν) .
# ```
@variable a₇ᶜ¹

# ```math
# a_7^{\ln}(ν) = a_7^{\ln}(0) + ν a_7^{\ln 1}(ν) .
# ```
@variable a₇ˡⁿ¹

# ## The binding energy
#
# [Eq. (74)](@id BiniDamour2013b.Eq_74) gives the coefficients of the binding energy.  The
# text above it says that the equation suppresses the argument ``ν`` of the four functions,
# and that it separates the logarithms: ``e_\mathrm{nPN}^c`` is the part of a coefficient
# without ``\ln x``, and ``e_\mathrm{nPN}^{\ln}`` is the coefficient of ``\ln x``.  The
# equation is shown one coefficient at a time, each with its code below it.
# ```math
# e_\mathrm{1PN}(ν) = -\frac{1}{12} ν - \frac{3}{4} .
# ```
@variable e₁ₚₙ = -1/12 * ν - 3/4

# ```math
# e_\mathrm{2PN}(ν) = -\frac{1}{24} ν^2 + \frac{19}{8} ν - \frac{27}{8} .
# ```
@variable e₂ₚₙ = -1/24 * ν^2 + 19/8 * ν - 27/8

# ```math
# e_\mathrm{3PN}(ν) = -\frac{35}{5184} ν^3 - \frac{155}{96} ν^2 + \frac{34445}{576} ν
#   - \frac{205}{96} π^2 ν - \frac{675}{64} .
# ```
@variable e₃ₚₙ = -35/5184 * ν^3 - 155/96 * ν^2 + 34445/576 * ν - 205/96 * π^2 * ν - 675/64

# ```math
# \begin{aligned}
# e_\mathrm{4PN}^c(ν) &= -\frac{3969}{128} + \frac{77}{31104} ν^4 + \frac{301}{1728} ν^3
#   + \left(-\frac{498449}{3456} + \frac{3157}{576} π^2\right) ν^2 \\
# &+ \Biggl(-\frac{123671}{5760} + \frac{1792}{15} \ln(2) + \frac{9037}{1536} π^2
#   + \frac{896}{15} γ\Biggr) ν .
# \end{aligned}
# ```
@variable e₄ₚₙᶜ =
    -3969/128 + 77/31104 * ν^4 + 301/1728 * ν^3 + (-498449/3456 + 3157/576 * π^2)ν^2 +
    (-123671/5760 + 1792/15 * ln(2) + 9037/1536 * π^2 + 896/15 * γₑ)ν

# ```math
# e_\mathrm{4PN}^{\ln}(ν) = \frac{448}{15} ν .
# ```
@variable e₄ₚₙˡⁿ = 448/15 * ν

# ```math
# \begin{aligned}
# e_\mathrm{5PN}^c(ν) &= -\frac{45927}{512} + \frac{1}{512} ν^5 + \frac{55}{512} ν^4
#   + \left(-\frac{1353}{256} π^2 + \frac{69423}{512}\right) ν^3 \\
# &+ \left(-\frac{21337}{1024} π^2 + 3 a_6^{c1} - \frac{896}{5} \ln(2) - \frac{448}{5} γ
#   + \frac{893429}{2880}\right) ν^2 \\
# &+ \left(-\frac{228916843}{115200} - \frac{9976}{35} γ + \frac{729}{7} \ln(3)
#   - \frac{23672}{35} \ln(2) + \frac{126779}{512} π^2\right) ν .
# \end{aligned}
# ```
@variable e₅ₚₙᶜ =
    -45927/512 + 1/512 * ν^5 + 55/512 * ν^4 + (-1353/256 * π^2 + 69423/512)ν^3 +
    (-21337/1024 * π^2 + 3a₆ᶜ¹ - 896/5 * ln(2) - 448/5 * γₑ + 893429/2880)ν^2 +
    (
        -228916843/115200 - 9976/35 * γₑ + 729/7 * ln(3) - 23672/35 * ln(2) +
        126779/512 * π^2
    )ν

# ```math
# e_\mathrm{5PN}^{\ln}(ν) = -\frac{4988}{35} ν - \frac{656}{5} ν^2 .
# ```
@variable e₅ₚₙˡⁿ = -4988/35 * ν - 656/5 * ν^2

# ```math
# e_\mathrm{5.5PN}(ν) = \frac{10}{3} ν \left(\frac{13696}{525} π + ν a_{6.5}^{c1}\right) .
# ```
@variable e₅₅ₚₙ = 10/3 * ν * (13696/525 * π + ν * a₆₅ᶜ¹)

# ```math
# \begin{aligned}
# e_\mathrm{6PN}^c(ν) &= -\frac{264627}{1024} + \frac{2717}{6718464} ν^6
#   + \frac{5159}{248832} ν^5
#   + \left(\frac{272855}{124416} π^2 - \frac{20543435}{373248}\right) ν^4 \\
# &+ \Biggl(\frac{1232}{27} γ + \frac{6634243}{110592} π^2 - \frac{11}{2} a_6^{c1}
#   - \frac{71700787}{51840} + \frac{2464}{27} \ln(2)\Biggr) ν^3 \\
# &+ \Biggl(\frac{113176680983}{14515200} + \frac{18491}{2304} π^4
#   + \frac{246004}{105} \ln(2) + \frac{112772}{105} γ + \frac{11}{2} a_6^{c1}
#   + \frac{2}{3} a_7^{\ln 1} \\
# &+ \frac{11}{3} a_7^{c1} - \frac{86017789}{110592} π^2
#   - \frac{2673}{14} \ln(3)\Biggr) ν^2
#   + \biggl(-\frac{389727504721}{43545600} + \frac{74888}{243} \ln(2) \\
# &- \frac{7128}{7} \ln(3) - \frac{30809603}{786432} π^4 - \frac{3934568}{8505} γ
#   + \frac{9118627045}{5308416} π^2\Biggr) ν .
# \end{aligned}
# ```
@variable e₆ₚₙᶜ =
    -264627/1024 + 2717/6718464 * ν^6 + 5159/248832 * ν^5 +
    (272855/124416 * π^2 - 20543435/373248)ν^4 +
    (
        1232/27 * γₑ + 6634243/110592 * π^2 - 11/2 * a₆ᶜ¹ - 71700787/51840 +
        2464/27 * ln(2)
    )ν^3 +
    (
        113176680983/14515200 + 18491/2304 * π^4 + 246004/105 * ln(2) +
        112772/105 * γₑ + 11/2 * a₆ᶜ¹ + 2/3 * a₇ˡⁿ¹ +
        11/3 * a₇ᶜ¹ - 86017789/110592 * π^2 - 2673/14 * ln(3)
    )ν^2 +
    (
        -389727504721/43545600 + 74888/243 * ln(2) -
        7128/7 * ln(3) - 30809603/786432 * π^4 - 3934568/8505 * γₑ +
        9118627045/5308416 * π^2
    )ν

# ```math
# e_\mathrm{6PN}^{\ln}(ν) = -\frac{1967284}{8505} ν + \frac{24464}{135} ν^3
#   + \frac{39754}{105} ν^2 + \frac{11}{3} ν^2 a_7^{\ln 1} .
# ```
@variable e₆ₚₙˡⁿ =
    -1967284/8505 * ν + 24464/135 * ν^3 + 39754/105 * ν^2 + 11/3 * ν^2 * a₇ˡⁿ¹

# Eq. (6) uses the whole coefficients at 4PN, 5PN, and 6PN, which the text above Eq. (74)
# defines as sums:
# ```math
# e_\mathrm{4PN}(ν, \ln x) \equiv e_\mathrm{4PN}^c(ν) + e_\mathrm{4PN}^{\ln}(ν) \ln x .
# ```
@variable e₄ₚₙ = e₄ₚₙᶜ + e₄ₚₙˡⁿ * ln(x)

# ```math
# e_\mathrm{5PN}(ν, \ln x) \equiv e_\mathrm{5PN}^c(ν) + e_\mathrm{5PN}^{\ln}(ν) \ln x .
# ```
@variable e₅ₚₙ = e₅ₚₙᶜ + e₅ₚₙˡⁿ * ln(x)

# ```math
# e_\mathrm{6PN}(ν, \ln x) \equiv e_\mathrm{6PN}^c(ν) + e_\mathrm{6PN}^{\ln}(ν) \ln x .
# ```
@variable e₆ₚₙ = e₆ₚₙᶜ + e₆ₚₙˡⁿ * ln(x)

# [Eq. (6)](@id BiniDamour2013b.Eq_6), in the introduction, gives the binding energy as a
# series in these coefficients:
# ```math
# \begin{aligned}
# E_B(x; ν) = {} & -\frac{1}{2} μ c^2 x (1 + e_\mathrm{1PN}(ν) x + e_\mathrm{2PN}(ν) x^2 \\
# & + e_\mathrm{3PN}(ν) x^3 + e_\mathrm{4PN}(ν, \ln x) x^4 \\
# & + e_\mathrm{5PN}(ν, \ln x) x^5 + e_\mathrm{5.5PN}(ν) x^{5.5} \\
# & + e_\mathrm{6PN}(ν, \ln x) x^6 + o(x^6)) .
# \end{aligned}
# ```
# The paper prints the power of the 5.5PN term as ``x^{5.5}``, which the code writes as
# `x^(11/2)`, because a decimal is an error in a reference module.
@pn_expression eq="6" E_B =
    -1/2 * μ * c^2 * x * @pn_expansion(
        1 +
        e₁ₚₙ * x +
        e₂ₚₙ * x^2 +
        e₃ₚₙ * x^3 +
        e₄ₚₙ * x^4 +
        e₅ₚₙ * x^5 +
        e₅₅ₚₙ * x^(11/2) +
        e₆ₚₙ * x^6
    )

#-
end # module BiniDamour2013b

@testitem "Bini and Damour (2013b) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit without eccentricity and doesn't require a particular
    # convention.  The four functions that the paper leaves undetermined don't have
    # formulas, so they are given the exact values of `undetermined` in the first call.  In
    # the second, three of them are replaced by the quantities of the reference modules that
    # supply them, and `a₇ᶜ¹`, which isn't supplied by any of them, by zero.  The domains of
    # those modules require harmonic coordinates, so the second call doesn't have a sample
    # in ADM coordinates.
    using PostNewtonian: check_reference, PNApproximation, ADM
    using PostNewtonian: BiniDamour2013b, BiniEtAl2020b, BiniEtAl2020c, PortoRiva2026
    using PostNewtonian.BiniDamour2013b: a₆ᶜ¹, a₆₅ᶜ¹, a₇ᶜ¹, a₇ˡⁿ¹
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: undetermined

    harmonic = PNApproximation(undetermined...)
    adm = PNApproximation(undetermined...; coordinates=ADM())
    @test isempty(
        check_reference(
            BiniDamour2013b,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )

    supplied = PNApproximation(
        a₆ᶜ¹ => PortoRiva2026.a₆ᶜ¹,
        a₆₅ᶜ¹ => BiniEtAl2020b.a₆₅ᶜ¹,
        a₇ᶜ¹ => 0,
        a₇ˡⁿ¹ => BiniEtAl2020c.a₇ˡⁿ¹,
    )
    @test isempty(
        check_reference(
            BiniDamour2013b,
            aligned_spins => supplied,
            equal_masses => supplied,
            precessing => supplied;
            outside=(eccentric => supplied,),
        ),
    )
end
