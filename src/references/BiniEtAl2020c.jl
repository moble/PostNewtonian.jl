# # Bini et al. (2020c)
#
# [BiniEtAl2020c](@Citet) split the conservative dynamics of two bodies without spin into a
# part that is nonlocal in time and a local part, and compute the local part at 6PN, apart
# from four numerical coefficients.  This page transcribes one entry of Table VI of
# arXiv:2004.05407v1, the coefficient of the logarithm at 6PN in the nonlocal part of the
# potential ``A`` of the effective-one-body (EOB) formalism.  From it the package takes the
# function ``a_7^{\ln 1}(ν)``, which [BiniDamour2013b](@citet) left undetermined.

@formulas module BiniEtAl2020c

# ## Notation
#
# The paper uses the symmetric mass ratio ``ν = m_1 m_2 / M^2`` without stating its
# definition, and Section IX writes ``M = m_1 + m_2`` for the total mass.
import PostNewtonian: ν

# ## Domain
#
# The nonlocal potentials are found in Section IV by matching averages over elliptic orbits,
# so the coefficient holds for bound orbits.  Other papers supply the terms of the dynamics
# that depend on the spins.
#
# Section II defines the nonlocal part of the action with the separation in harmonic
# coordinates, so the domain names them.  The coefficient does not involve the spins.
iscompatible(binary, approximation) = isbound(binary) && isharmonic(approximation)

# ## The logarithm of the potential at 6PN
#
# Eq. (4.1), in Section IV, writes the squared effective Hamiltonian of the EOB formalism
# with the potentials ``A(u; ν)``, ``\bar D(u; ν)``, and ``\widehat Q(u, p_r; ν)``, where
# ``u = 1/r = G M / r^\mathrm{phys}``.  In this definition the paper sets ``c = 1``, which
# does not affect the coefficients, because they are dimensionless.  Eq. (4.4) splits each
# potential into a local part and a nonlocal one, and Eq. (4.12) writes the nonlocal part
# of ``A`` through 6PN as
# ```math
# δA = a_5^\mathrm{nonloc} u^5 + a_6^\mathrm{nonloc} u^6 + a_7^\mathrm{nonloc} u^7 .
# ```
# The text below it splits each coefficient into a constant part and the coefficient of a
# logarithm, as in ``a_5^\mathrm{nonloc} = a_5^\mathrm{nl,c} + a_5^\mathrm{nl,log} \ln(u)``.
# Table VI gives the coefficients at 6PN of the h-route, for which Section IV sets the
# flexibility factor ``f`` of Section II to 1.  Its entry for the coefficient of the
# logarithm in ``a_7^\mathrm{nonloc}`` is
# ```math
# a_7^\mathrm{nl,log} = -\frac{2522}{405} ν + \frac{50636}{315} ν^2 + 16 ν^3 .
# ```
# A name in Julia cannot contain a comma, so ``a_7^\mathrm{nl,log}`` is `a₇ⁿˡˡᵒᵍ`.
@variable a₇ⁿˡˡᵒᵍ = -2522/405 * ν + 50636/315 * ν^2 + 16ν^3

# ## The undetermined function of Bini and Damour
#
# Eq. (73) of [BiniDamour2013b](@citet) expands the same potential through 6PN, with the
# term ``ν a_7^{\ln}(ν) \ln(u) u^7``, and the text below it splits the coefficient as
# ```math
# a_7^{\ln}(ν) = a_7^{\ln}(0) + ν a_7^{\ln 1}(ν) ,
# ```
# where ``a_7^{\ln}(0) = -2522/405``, the coefficient of ``\ln(u)`` in their Eq. (67c), is
# also the coefficient of ``ν`` in Table VI.  Below Eq. (6.7) the paper notes that the
# terms in ``\ln u`` are linked to the nonlocality in time, and the local potentials of the
# f-route in Table X contain none.  By Eq. (2.11), the local Hamiltonian of the h-route
# differs from that of the f-route only by the term ``Δ^\mathrm{f-h} H`` of Eq. (2.9),
# which is proportional to ``\ln f(t)`` and which the text below Eq. (2.11) calls a local
# function of the dynamical variables.  So ``ν a_7^{\ln}(ν) = a_7^\mathrm{nl,log}``, and
# dividing the entry of Table VI by ``ν`` gives
# ```math
# \begin{aligned}
# a_7^{\ln}(ν) &= -\frac{2522}{405} + ν \left(\frac{50636}{315} + 16 ν\right) , \\
# a_7^{\ln 1}(ν) &= \frac{50636}{315} + 16 ν .
# \end{aligned}
# ```
@variable a₇ˡⁿ¹ = 50636/315 + 16ν

#-
end # module BiniEtAl2020c

@testitem "Bini et al. (2020c) upholds the contract of a reference module" setup = [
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
    using PostNewtonian: check_reference, BiniEtAl2020c
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, unbound
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            BiniEtAl2020c,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(unbound => harmonic, aligned_spins => adm),
        ),
    )
end
