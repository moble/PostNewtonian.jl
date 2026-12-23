# # Gerosa et al. (2015b)
#
# [GerosaEtAl2015b](@Citet) study binary black holes whose spins are aligned or
# antialigned with the orbital angular momentum, an arrangement that the precession of the
# spins leaves unchanged.  They show that it can be unstable: when the spin of the heavier
# hole is aligned and the spin of the lighter is antialigned, a small misalignment grows
# large while the separation of the holes lies between two values.  This page transcribes
# those two values, Eq. (2) of arXiv:1506.09116v2, and the frequencies of the waves that the
# paper gives at them.

@formulas module GerosaEtAl2015b

# ## Notation
#
# The paragraph on generic spin precession sets ``G = c = 1``, so neither appears below.
# It defines the total mass ``M = m_1 + m_2`` and the mass ratio ``q = m_2/m_1 \leq 1``, so
# body 1 is the heavier.
import PostNewtonian: M₁ as m₁, M₂ as m₂, M

# The paper's mass ratio, which is ≤ 1.
@variable q = m₂/m₁

# The same paragraph writes the spins as ``\mathbf{S}_i = χ_i m_i^2 \hat{\mathbf{S}}_i``,
# so ``χ_1`` and ``χ_2`` are the magnitudes of the dimensionless spins, which are the
# vocabulary's `χ₁` and `χ₂`.
import PostNewtonian: χ₁, χ₂

# ## Domain
#
# The paper treats black holes on quasicircular orbits whose spins are aligned or
# antialigned with the orbital angular momentum.  Eq. (2) involves only the masses and the
# magnitudes of the spins, which every binary has, so the domain names no kind of body.
# The paper numbers the heavier body 1, but
# Eq. (2) takes the same values when the labels of the bodies are exchanged, so the domain
# does not say which body is the heavier.  The four configurations are distinct only for
# unequal masses, as the introduction notes, and Eq. (2) diverges when the masses are
# equal.  The domain cannot exclude that case, because it is a condition on the values of
# the masses rather than on the kind of binary.
#
# The paper names neither coordinates nor spin variables, so the domain names neither.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isspinaligned(binary)

# ## The up–down instability
#
# The introduction names the four configurations in which the spins lie along the orbital
# angular momentum: up–up, up–down, down–up, and down–down.  The first word gives the
# direction of the spin of the heavier body, and the second that of the lighter, with "up"
# for aligned and "down" for antialigned.  The up–down configuration is unstable while the
# separation satisfies ``r_{\mathrm{ud}-} < r < r_{\mathrm{ud}+}``, and
# [Eq. (2)](@id GerosaEtAl2015b.Eq_2) gives these bounds as
# ```math
# r_{\mathrm{ud}\pm} = \frac{(\sqrt{χ_1} \pm \sqrt{q χ_2})^4}{(1 - q)^2} M .
# ```
# The upper sign gives the larger bound.
@variable r_ud₊ = (√χ₁ + √(q * χ₂))^4 / (1 - q)^2 * M

# The lower sign gives the smaller bound.
@variable r_ud₋ = (√χ₁ - √(q * χ₂))^4 / (1 - q)^2 * M

# The paragraph "GW astronomy" gives the frequencies of the gravitational waves emitted at
# these separations:
# ```math
# f_{\mathrm{ud}\pm} \simeq 6.4 \times 10^4 \, \mathrm{Hz}
#   \left(\frac{M}{M_\odot}\right)^{-1}
#   \frac{(1 - q)^3}{(\sqrt{χ_1} \pm \sqrt{q χ_2})^6} .
# ```
# This is Kepler's law ``Ω = \sqrt{G M / r^3}`` at ``r_{\mathrm{ud}\pm}``, with the
# frequency of the waves ``f = Ω / π``, and the number in front is ``c^3 / (π G M_\odot)``
# rounded to two digits.  The code writes that factor exactly, with ``M`` in place of
# ``M_\odot``.  The paper takes ``q \leq 1``, where ``(1 - q)^3`` is ``|1 - q|^3``, and the
# code writes ``\sqrt{(1 - q)^6}``, so that the frequencies, like Eq. (2), take the same
# values when the labels of the bodies are exchanged.  The upper sign gives the lower
# frequency, at the larger separation.
@variable f_ud₊ = c^3 * √((1 - q)^6) / (π * G * M * (√χ₁ + √(q * χ₂))^6)

# The lower sign gives the higher frequency, at the smaller separation.
@variable f_ud₋ = c^3 * √((1 - q)^6) / (π * G * M * (√χ₁ - √(q * χ₂))^6)

# The paper doesn't have symbols for the orbital frequencies at these separations.  As on
# the page of [HannaEtAl2008](@citet), the frequency of the waves is twice the orbital
# frequency, so that orbital frequency is ``Ω = π f``.
@variable Ω_ud₊ = π * f_ud₊

# The same holds for the lower sign.
@variable Ω_ud₋ = π * f_ud₋

#-
end # module GerosaEtAl2015b

@testitem "Gerosa et al. (2015b) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits orbits without eccentricity whose spins lie along the orbital
    # angular momentum, and it doesn't require a particular kind of body or convention, so a
    # binary that doesn't store its bodies and samples in ADM coordinates or with the
    # canonical spins are inside, and a precessing binary and an eccentric binary with
    # aligned spins are outside.  Eq. (2) divides by the square of `1 - q`, where `q` is the
    # mass ratio, so it diverges for equal masses; a domain can't state a condition on
    # values, so the samples don't include equal masses.
    using PostNewtonian: check_reference, GerosaEtAl2015b
    using .ReferenceSamples: aligned_spins, without_bodies, precessing, eccentric_aligned
    using .ReferenceSamples: harmonic, adm, canonical

    @test isempty(
        check_reference(
            GerosaEtAl2015b,
            aligned_spins => harmonic,
            without_bodies => harmonic,
            aligned_spins => adm,
            aligned_spins => canonical;
            outside=(precessing => harmonic, eccentric_aligned => harmonic),
        ),
    )
end
