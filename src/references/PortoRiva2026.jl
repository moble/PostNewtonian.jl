# # Porto and Riva (2026)
#
# [PortoRiva2026](@Citet) compute the scattering of two black holes at 5PN, including the
# nonlinear effects of radiation reaction, and isolate a conservative part of the dynamics
# with Feynman's prescription.  From that conservative dynamics they determine the rational
# parts of the terms of order ``ν^2`` in two coefficients of the effective-one-body (EOB)
# Hamiltonian at 5PN, which earlier work had left open.  This page transcribes one of those
# coefficients, ``a_6^\mathrm{loc}``, from Eq. (6.6) of arXiv:2604.09545v3, and the
# coefficient of ``ν^2`` in it that the competing "γ-3" prescription gives, from Eq. (6.8).
# The package uses them through the function ``a_6^{c1}`` of [BiniDamour2013b](@citet), as
# the last section explains.

@formulas module PortoRiva2026

# ## Notation
#
# Below Eq. (2.15), Section 2.2 defines the total mass ``M = m_1 + m_2`` and the symmetric
# mass ratio ``ν = m_1 m_2 / M^2``.
import PostNewtonian: ν

# In Section 4.3 the authors find the rational parts of the coefficients of ``ν^2`` by
# matching their scattering angle to that of the "Tutti-Frutti" framework of
# [BiniEtAl2020b](@citet).  In that framework the radial potential ``A`` of the EOB
# Hamiltonian is a series in ``u = G M / (c^2 r)``, where ``r`` is the EOB separation, and
# the coefficient ``a_6`` of ``u^6`` is the sum of a local part ``a_6^\mathrm{loc}`` and a
# nonlocal part.  Table VII of that paper gives ``a_6^\mathrm{loc}`` with its coefficient of
# ``ν^2`` left open.  The coefficients are dimensionless, so the paper's units, in which
# ``c = 1``, do not affect them.
#
# Unicode has no superscript ``ν``, so the code writes the superscript ``ν^2`` of
# Eq. (6.8) as `ᵛ²`.

# ## Domain
#
# The coefficients are parameters of the EOB Hamiltonian, so they do not depend on the
# shape of the orbit.  The terms that depend on the spins or on the deformations of the
# bodies are separate, and other papers supply them.
#
# The authors derive their forces in the background harmonic gauge, as Section 4.2.1 says
# above Eq. (4.19), and the division of ``a_6`` into local and nonlocal parts that they take
# from [BiniEtAl2020b](@citet) is defined by a scale built from the separation in harmonic
# coordinates.  The domain therefore names harmonic coordinates.  The coefficients do not
# involve the spins.
iscompatible(binary, approximation) = isharmonic(approximation)

# ## Feynman's prescription
#
# In Section 2.4 the authors define the conservative part of the dynamics with Feynman's
# prescription, and keep only the local part of its memory-like terms, which the
# Poincaré–Bertrand decomposition of Appendix B separates from a nonlocal remainder.  They
# call this procedure the PB prescription.  [Eq. (6.6)](@id PortoRiva2026.Eq_6_6) gives the
# coefficient that follows from it:
# ```math
# a_6^\mathrm{loc} = \left(-\frac{1026301}{1575} + \frac{246367}{3072} π^2\right) ν
#   + \left(-\frac{1718599}{1575} + \frac{25911}{256} π^2\right) ν^2 + 4 ν^3 .
# ```
@variable eq="6_6" a₆ˡᵒᶜ =
    (-1026301/1575 + 246367/3072 * π^2)ν + (-1718599/1575 + 25911/256 * π^2)ν^2 + 4ν^3

# ## The γ-3 prescription
#
# In Section 5.4 the authors apply the γ-3 prescription of [DriesseEtAl2026](@citet) to the
# same calculation.  In that prescription the memory-like contributions are computed with
# retarded propagators, and their sign is the opposite of that in Feynman's.  Which of the
# two prescriptions is right for the conservative dynamics is not settled.  The authors
# argue for Feynman's in Section 6.  The package uses Feynman's value by default, and an
# approximation can choose the γ-3 value instead.
#
# In Section 6 the authors extend the γ-3 prescription through 5PN, and
# [Eq. (6.8)](@id PortoRiva2026.Eq_6_8) gives the coefficient of ``ν^2`` in
# ``a_6^\mathrm{loc}`` that it yields:
# ```math
# a_{6\mathrm{loc}}^{ν^2(γ\text{-}3)} = -\frac{742757}{700} + \frac{25911}{256} π^2
#   - \frac{907}{400} π^2 .
# ```
# The paper prints the last term in blue.  The terms in ``π^2`` of the tail-like and
# memory-like contributions at ``\mathcal{O}(G^6 ν^2)`` cancel in Feynman's prescription,
# and this term is what remains of them in the γ-3 prescription.
@variable eq="6_8" a₆ˡᵒᶜᵛ²⁽ᵞ⁻³⁾ = -742757/700 + 25911/256 * π^2 - 907/400 * π^2

# ## The undetermined function of Bini and Damour
#
# Eq. (73) of [BiniDamour2013b](@citet) writes the coefficient of ``u^6`` in ``A``, apart
# from its logarithm, as ``ν a_6^c(ν)``, and the text below it defines the undetermined
# function ``a_6^{c1}`` by ``a_6^c(ν) = a_6^c(0) + ν a_6^{c1}(ν)``, in which ``a_6^c(0)``
# does not depend on ``ν``.  The terms of order ``ν^2`` and higher in that coefficient are
# therefore ``ν^2 a_6^{c1}``.  The local ones are the terms of Eq. (6.6) beyond the first.
# The page of [BiniEtAl2020b](@citet) gives the nonlocal ones as
# ``ν^2 a_6^{\mathrm{nl},c1}``, and explains, after [BiniEtAl2020d](@citet), why the two
# parts belong to the same division of ``a_6``, as their sum requires: a local coefficient
# found by matching a total scattering angle is the coefficient of the h-route, which is the
# division of that page's Table IV.  The local terms, divided by ``ν^2``, are the
# local part of ``a_6^{c1}``, which this page writes ``a_6^{\mathrm{loc},c1}``:
# ```math
# a_6^{\mathrm{loc},c1} = \left(-\frac{1718599}{1575} + \frac{25911}{256} π^2\right) + 4 ν .
# ```
@variable a₆ˡᵒᶜᶜ¹ = (-1718599/1575 + 25911/256 * π^2) + 4ν

# The module imports the nonlocal part, ``a_6^{\mathrm{nl},c1}``, from the page of
# [BiniEtAl2020b](@citet).  The sum of the two parts is the value, in Feynman's
# prescription, of the undetermined function ``a_6^{c1}`` of [BiniDamour2013b](@citet):
# ```math
# a_6^{c1} = a_6^{\mathrm{loc},c1} + a_6^{\mathrm{nl},c1} .
# ```
import ..BiniEtAl2020b: a₆ⁿˡᶜ¹
@variable a₆ᶜ¹ = a₆ˡᵒᶜᶜ¹ + a₆ⁿˡᶜ¹

# Eq. (6.8) gives only the coefficient of ``ν^2`` in the γ-3 prescription.  The other terms
# of Eq. (6.6) are those of Table VII of [BiniEtAl2020b](@citet), which do not depend on
# that coefficient, so in the γ-3 prescription the local part of ``a_6^{c1}`` differs only
# in its first term:
# ```math
# a_6^{\mathrm{loc},c1(γ\text{-}3)} = a_{6\mathrm{loc}}^{ν^2(γ\text{-}3)} + 4 ν .
# ```
@variable a₆ˡᵒᶜᶜ¹⁽ᵞ⁻³⁾ = a₆ˡᵒᶜᵛ²⁽ᵞ⁻³⁾ + 4ν

#-
end # module PortoRiva2026

@testitem "Porto and Riva (2026) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit in harmonic coordinates, so precessing binaries are
    # inside, and ADM coordinates are outside.  The eccentric and unbound binaries of the
    # samples don't store the masses, so neither is a sample.  `a₆ᶜ¹` is a sum with the
    # nonlocal part from Bini et al. (2020b), whose domain admits only bound orbits, so it
    # will refuse an unbound binary that this domain admits, once a state of unbound orbits
    # stores the masses.
    using PostNewtonian: check_reference, PortoRiva2026
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, harmonic, adm

    @test isempty(
        check_reference(
            PortoRiva2026,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(aligned_spins => adm,),
        ),
    )
end
