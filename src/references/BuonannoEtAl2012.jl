# # Buonanno et al. (2012)
#
# [BuonannoEtAl2012](@Citet) compute the spin terms of the gravitational waveform of a
# compact binary through 2PN order, with the spins in any direction and with the quadrupoles
# that the spins induce in the bodies.  This page defines their effective spins, Eq. (3.4)
# of arXiv:1209.6349v2, which the corrected spin–spin terms of [BoyleEtAl2014](@citet) use;
# the rest of the paper isn't transcribed, because the package doesn't use it.  Earlier
# versions of the package cited Eqs. (4.13) and (4.15), the spin–orbit and spin–spin terms
# of the waveform tensor at 2PN, for the modes of precessing binaries.  The package takes
# those modes from [BoyleEtAl2014](@citet), whose terms at 2PN agree with Eqs. (4.13) and
# (4.15) once the spin–spin terms are corrected with these effective spins.

@formulas module BuonannoEtAl2012

# ## Notation
#
# Section II C defines each spin as ``c`` times the angular momentum of its body, so ``S_A =
# G m_A^2 χ_A``, and the power of ``1/c`` is not hidden inside the spin.  The package's `S⃗₁`
# is the angular momentum itself, so the module defines the spins of the paper.
import PostNewtonian: M₁ as m₁, M₂ as m₂, M as m
import PostNewtonian: χ⃗₁, χ⃗₂
@variable S⃗₁ = G * m₁^2 * χ⃗₁
@variable S⃗₂ = G * m₂^2 * χ⃗₂

# [Eq. (3.4)](@id BuonannoEtAl2012.Eq_3_4) defines the effective spins
# ```math
# \begin{aligned}
# \boldsymbol{S}_0^+ &= \frac{m}{m_1} \left(\frac{κ_1}{κ_2}\right)^{1/4}
#   (1 + \sqrt{1 - κ_1 κ_2})^{1/2} \boldsymbol{S}_1 \\
# &+ \frac{m}{m_2} \left(\frac{κ_2}{κ_1}\right)^{1/4}
#   (1 - \sqrt{1 - κ_1 κ_2})^{1/2} \boldsymbol{S}_2 ,
# \end{aligned}
# ```
# and ``\boldsymbol{S}_0^-``, which is obtained by exchanging the labels 1 and 2.  Here ``m
# \equiv m_1 + m_2`` (Section III), and each ``κ_A`` measures the quadrupole that the spin
# of body ``A`` induces; Section II A gives ``κ_A = 1`` for an isolated black hole.
# Footnote 2 gives the limit in which one ``κ_A`` vanishes, which the module doesn't take,
# so the components of `S⃗₀⁺` aren't finite there.  When ``κ_1 κ_2 > 1``, as in a binary
# with a neutron star, the effective spins are complex, but the paper uses them only in
# products that are symmetric under the exchange of ``\boldsymbol{S}_0^+`` and
# ``\boldsymbol{S}_0^-``, and those are real.  The module defines `S⃗₀⁺` and `S⃗₀⁻` by this
# equation, with spins of constant magnitude, as the package's are.  They are computed in
# real numbers, so both raise a `DomainError` when ``κ_1 κ_2 > 1``, because the package
# doesn't yet form the real products.  The paper builds them from the spins of its equations
# of motion, and Eqs. (3.7) show that these differ from the spins of constant magnitude at
# relative 1PN order.  The difference lies beyond the order of every equation in which the
# paper uses the effective spins.
import PostNewtonian: κ₁, κ₂

@variable eq="3_4" S⃗₀⁺ =
    m/m₁ * (κ₁/κ₂)^(1/4) * (1 + √(1 - κ₁ * κ₂))^(1/2) * S⃗₁ +
    m/m₂ * (κ₂/κ₁)^(1/4) * (1 - √(1 - κ₁ * κ₂))^(1/2) * S⃗₂

# The sentence below Eq. (3.4) obtains ``\boldsymbol{S}_0^-`` by exchanging the labels of
# the bodies.
@variable S⃗₀⁻ = S⃗₀⁺(swapped(binary))

# ## Domain
#
# Eq. (3.4) holds for any orbit.  The paper works in harmonic gauge (Section II C), under
# the covariant supplementary condition (Section II A), and gives its results in spins of
# constant magnitude (Section III), so the domain names both conventions.
iscompatible(binary, approximation) =
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

#-
end # module BuonannoEtAl2012

@testitem "Buonanno et al. (2012) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The paper works in harmonic coordinates with the covariant spins of conserved norm,
    # so ADM coordinates and the canonical spins are outside.  The domain admits any orbit
    # and any bodies, but the eccentric sample doesn't store the masses, and the effective
    # spins raise a `DomainError` when `κ₁ * κ₂ > 1`, as for a neutron star, so the samples
    # inside are on orbits without eccentricity, and the only one with stars is
    # `small_κ`, whose `κ₁ κ₂ < 1`.  For black holes the fourth roots are 1 and the inner
    # root is 0, so every factor of Eq. (3.4) is evaluated only on that sample.
    using PostNewtonian: check_reference, BuonannoEtAl2012
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, small_κ
    using .ReferenceSamples: harmonic, adm, canonical

    @test isempty(
        check_reference(
            BuonannoEtAl2012,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            small_κ => harmonic;
            outside=(aligned_spins => adm, aligned_spins => canonical),
        ),
    )
end
