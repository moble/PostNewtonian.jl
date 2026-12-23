# # Jaranowski and Schäfer (2013)
#
# [JaranowskiSchafer2013](@Citet) use dimensional regularization to compute six
# coefficients of the 4PN Hamiltonian of two point masses that their earlier work had left
# open, and from it the binding energy of circular orbits at 4PN, in which the coefficient
# of ``ν^2`` is new.  This page transcribes that binding energy, Eqs. (5.1) and (5.2) of
# arXiv:1303.3225v1, the only version.  The package keeps this page as a cross-check,
# because the paper prints the coefficient linear in ``ν`` at 4PN only as a numerical
# estimate.

@formulas module JaranowskiSchafer2013

# ## Notation
#
# Section IV defines the total mass ``M \equiv m_1 + m_2``, the reduced mass
# ``μ \equiv m_1 m_2 / M``, and the symmetric mass ratio ``ν \equiv μ / M``.  It also
# defines the reduced Hamiltonian ``\hat{H} \equiv (H - M c^2) / μ``, which omits the rest
# energy.  Section V computes the binding energy ``E`` of Eq. (5.1) from this Hamiltonian,
# so ``E`` omits the rest energy too.
import PostNewtonian: μ, ν

# Section V defines the frequency parameter ``x \equiv (G M ω / c^3)^{2/3}``, where ``ω`` is
# the angular frequency of the orbit, and takes the regularization scale ``s`` of the
# logarithms in the Hamiltonian to be ``c P``, where ``P`` is the period of the orbit.
#
# The energy of this paper is that of the conservative dynamics, as a function of the
# orbital frequency.  The package's `x` is defined from half the frequency of the (2,2)
# mode, which differs from ``ω`` at 4PN.  [Trestini2025](@citet) showed that the binding
# energy that enters the balance of energy has the same form through 4.5PN in the package's
# `x` as the conservative energy has in the orbital frequency, so Eq. (5.1) gives that
# binding energy when its ``x`` is read as the package's `x`.
import PostNewtonian: x

# ## Domain
#
# The binding energy of this page holds for orbits without eccentricity.  It omits the terms
# that depend on the spins or on the deformations of the bodies, which other papers supply.
#
# The paper works in ADM coordinates (Section II), but Eq. (5.1) gives the energy as a
# function of ``x`` and ``ν`` alone, so the domain names no coordinates.  The energy does
# not involve the spins, so the domain names no spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The binding energy
#
# Eq. (5.1) writes the binding energy as a series, and Eqs. (5.2) give its coefficients.
# The page types the coefficients first, so that each definition stands below the
# quantities that it names.  [Eq. (5.2a)](@id JaranowskiSchafer2013.Eq_5_2a) gives the
# coefficient at 1PN:
# ```math
# e_{\text{1PN}}(ν) = -\frac{3}{4} - \frac{1}{12} ν .
# ```
@variable eq="5_2a" e₁ₚₙ = -3/4 - 1/12 * ν

# [Eq. (5.2b)](@id JaranowskiSchafer2013.Eq_5_2b) gives the coefficient at 2PN:
# ```math
# e_{\text{2PN}}(ν) = -\frac{27}{8} + \frac{19}{8} ν - \frac{1}{24} ν^2 .
# ```
@variable eq="5_2b" e₂ₚₙ = -27/8 + 19/8 * ν - 1/24 * ν^2

# [Eq. (5.2c)](@id JaranowskiSchafer2013.Eq_5_2c) gives the coefficient at 3PN:
# ```math
# e_{\text{3PN}}(ν) = -\frac{675}{64}
#   + \left(\frac{34445}{576} - \frac{205}{96} π^2\right) ν
#   - \frac{155}{96} ν^2 - \frac{35}{5184} ν^3 .
# ```
@variable eq="5_2c" e₃ₚₙ =
    -675/64 + (34445/576 - 205/96 * π^2)ν - 155/96 * ν^2 - 35/5184 * ν^3

# The coefficient at 4PN linear in ``ν`` was computed numerically by
# [LeTiecEtAl2011b](@citet), the paper's Ref. [5], and is printed with an uncertainty of one
# in its last digit.  [BiniDamour2013a](@citet) later found its exact value, about 153.8838,
# in their [Eq. (32)](@ref BiniDamour2013a.Eq_32), which their page transcribes.  The exact
# value differs from the printed one by about 35 times that uncertainty.
# [Eq. (5.2d)](@id JaranowskiSchafer2013.Eq_5_2d) gives the coefficient at 4PN, without the
# logarithm that Eq. (5.1) adds to it:
# ```math
# e_{\text{4PN}}(ν) = -\frac{3969}{128} + 153.8803(1)\,ν
#   + \left(-\frac{498449}{3456} + \frac{3157}{576} π^2\right) ν^2
#   + \frac{301}{1728} ν^3 + \frac{77}{31104} ν^4 .
# ```
# The code takes the printed value, 153.8803, and marks it with `@decimals`.
@variable eq="5_2d" e₄ₚₙ =
    -3969/128 + @decimals(153.8803)ν + (-498449/3456 + 3157/576 * π^2)ν^2 +
    301/1728 * ν^3 + 77/31104 * ν^4

# [Eq. (5.1)](@id JaranowskiSchafer2013.Eq_5_1) gives the binding energy as a series in
# these coefficients:
# ```math
# \begin{aligned}
# & E(x;ν) = -\frac{μ c^2 x}{2} \biggl(
#   1 + e_{\text{1PN}}(ν)\,x + e_{\text{2PN}}(ν)\,x^2 \\
# & + e_{\text{3PN}}(ν)\,x^3
#   + \Big(e_{\text{4PN}}(ν) + \frac{448}{15} ν \ln x\Big)\,x^4
#   + \mathcal{O}\big(x^5\big) \biggr) .
# \end{aligned}
# ```
@pn_expression eq="5_1" E =
    -μ * c^2 * x / 2 * @pn_expansion(
        1 +
        e₁ₚₙ * x +
        e₂ₚₙ * x^2 +
        e₃ₚₙ * x^3 +
        (e₄ₚₙ + 448/15 * ν * ln(x))x^4
    )

#-
end # module JaranowskiSchafer2013

@testitem "Jaranowski and Schäfer (2013) upholds the contract of a reference module" setup =
    [ReferenceSamples] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit without eccentricity and doesn't require a particular
    # convention, so precessing binaries and a sample in ADM coordinates are inside, and an
    # eccentric binary is outside.  The coefficient that the paper prints as a decimal is
    # made an exact fraction by `@decimals`, so it passes the check in the strict type.
    using PostNewtonian: check_reference, JaranowskiSchafer2013
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            JaranowskiSchafer2013,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
