# # Bini and Damour (2013a)
#
# [BiniDamour2013a](@Citet) determine analytically the 4PN term of the radial potential
# ``A`` of the effective-one-body formalism.  For two bodies without spin, this potential
# encodes the conservative dynamics of circular orbits.  From it they obtain the part of the
# binding energy at 4PN that is linear in the symmetric mass ratio, for which
# [JaranowskiSchafer2013](@citet) had printed only a numerical estimate.  This page
# transcribes the coefficient of that part, Eq. (32) of arXiv:1305.4884v1, and the package
# uses it in place of the estimate.

@formulas module BiniDamour2013a

# ## Notation
#
# The introduction defines the reduced mass ``μ = m_1 m_2 / (m_1 + m_2)``, the total mass
# ``M := m_1 + m_2``, and the symmetric mass ratio ``ν := μ / M``.  Above Eq. (5) it writes
# ``γ`` for Euler's constant, which the code writes as `γₑ`.
#
# Section III B defines the binding energy ``E_B`` of a circular orbit by
# ``H^\mathrm{tot} = M c^2 + E_B``, where ``H^\mathrm{tot}`` is the total energy.  It also
# defines the frequency parameter ``x = (G M Ω / c^3)^{2/3}``, where ``Ω`` is the orbital
# frequency.  Eq. (24) gives the binding energy as a series in ``x``:
# ```math
# \begin{aligned}
# E_B(x; ν) &= -\frac{1}{2} μ c^2 x (1 + e_\mathrm{1PN}(ν) x + e_\mathrm{2PN}(ν) x^2 \\
# &+ e_\mathrm{3PN}(ν) x^3 + e_\mathrm{4PN}(ν, \ln x) x^4 + o(x^4)) .
# \end{aligned}
# ```
# The text above Eq. (26) expands the 4PN coefficient in powers of ``ν``, apart from its
# logarithmic term ``\frac{448}{15} ν \ln x``, and writes the coefficient of ``ν^k`` as
# ``e_\mathrm{4PN}^k``.
#
# The package's `x` is defined from half the frequency of the (2,2) mode, which differs from
# the orbital frequency at 4PN, the order of this page's coefficient.
# [Trestini2025](@citet) showed that the binding energy that enters the balance of energy
# has, as a function of the package's `x`, the same form through 4.5PN that the
# conservative energy of this paper has as a function of the orbital frequency.  The
# coefficient is therefore the same in either variable.

# ## Domain
#
# The coefficient is part of the binding energy of a circular orbit, so it holds for orbits
# without eccentricity.  It does not depend on the spins or on the deformations of the
# bodies, and other papers supply the terms that do.
#
# The coefficient follows from the potential ``A``, which Section I calls gauge-invariant,
# so the domain names no coordinates.  The coefficient does not involve the spins, so the
# domain names no spin variables either.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The binding energy at 4PN
#
# [Eq. (32)](@id BiniDamour2013a.Eq_32), in Section IV, gives ``e_\mathrm{4PN}^1``, first
# in terms of the coefficient ``a_5^{c0}`` of the potential ``A``, whose value Eq. (5b)
# gives, and then explicitly:
# ```math
# \begin{aligned}
# e_\mathrm{4PN}^1 &= \frac{91713}{640} - \frac{287}{64} π^2 + \frac{7}{3} a_5^{c0} \\
# &= -\frac{123671}{5760} + \frac{9037}{1536} π^2 + \frac{1792}{15} \ln 2
#   + \frac{896}{15} γ .
# \end{aligned}
# ```
# The code transcribes the second line, whose value Eq. (33) gives as ``153.8837968\ldots``.
# The text below Eq. (33) compares it with the estimate ``153.8803(1)`` of
# [LeTiecEtAl2011b](@citet) (the paper's Ref. [13]), which [JaranowskiSchafer2013](@citet)
# print in their [Eq. (5.2d)](@ref JaranowskiSchafer2013.Eq_5_2d).
@variable eq="32" e₄ₚₙ¹ = -123671/5760 + 9037/1536 * π^2 + 1792/15 * ln(2) + 896/15 * γₑ

#-
end # module BiniDamour2013a

@testitem "Bini and Damour (2013a) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit without eccentricity and doesn't require a particular
    # convention, so precessing binaries and a sample in ADM coordinates are inside, and an
    # eccentric binary is outside.
    using PostNewtonian: check_reference, BiniDamour2013a
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            BiniDamour2013a,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
