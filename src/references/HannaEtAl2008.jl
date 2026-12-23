# # Hanna et al. (2008)
#
# [HannaEtAl2008](@Citet) estimate the frequency of the gravitational waves at the end of
# the inspiral of a compact binary as the frequency at the innermost stable circular orbit
# (ISCO) of a test particle around the final black hole, with the final spin that Buonanno,
# Kidder, and Lehner (BKL) predict.  This page transcribes their fit to that frequency for
# bodies without spin, Eq. (5) of arXiv:0801.4297v2, with a correction of its denominator,
# and the orbital angular frequency at the ISCO that follows from it.

@formulas module HannaEtAl2008

# ## Notation
#
# The paper sets ``G = c = 1`` without saying so.  Below Eq. (2), Section 2 defines the
# total mass ``M = m_1 + m_2`` and the ratio of the masses ``q = m_1/m_2 \in [0, 1]``, so
# that body 1 is the lighter.  The same ``M`` stands for the mass of the final black hole
# in Eq. (1), since the paper takes the mass radiated after the ISCO to be small.  The
# package does not require its body 1 to be the lighter, so the module defines the paper's
# masses as the lighter and the heavier of the package's.
import PostNewtonian: M₁, M₂, M

# The paper's body 1 is the lighter.
@variable m₁ = min(M₁, M₂)

# The paper's body 2 is the heavier.
@variable m₂ = max(M₁, M₂)

# The paper's mass ratio, which is ≤ 1.
@variable q = m₁/m₂

# ## Domain
#
# Eq. (5) holds for bodies without spin on circular orbits.  A term of a series that does
# not depend on the spins is part of the answer for a spinning binary, but this fit is not:
# the spins change the spin of the final black hole, and with it the whole frequency, as
# Fig. 1 shows.  Table 1 gives the frequency for six binaries of a black hole and a neutron
# star, so the kinds of the bodies are not restricted.
#
# The fit depends on the masses alone, and the paper names no coordinates, so the domain
# names neither coordinates nor spin variables.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isnonspinning(binary)

# ## The frequency at the ISCO
#
# Below Eq. (4), the paper defines the frequency of the gravitational waves as
# ``f = Ω/π``, where ``Ω`` is the angular velocity of a circular orbit, so ``f`` is twice
# the orbital frequency, counted in cycles rather than radians.  Section 2 defines
# ``f_{\rm ISCO\,[BKL]}`` as this frequency at the ISCO of the final black hole, found by
# solving Eqs. (1) to (4), and [Eq. (5)](@id HannaEtAl2008.Eq_5) fits it for bodies
# without spin:
# ```math
# f_{\rm ISCO\,[BKL]}(M, q) \approx \left(0.8 q^{3} - 2.6 q^{2} + 2.8 q + 1\right)
#   \times \frac{1}{π (6 M)^{3/2}} .
# ```
# The fit spans every ratio ``q``: it gives the frequency of the Schwarzschild ISCO at
# ``q = 0`` and twice that at ``q = 1``, although the sentence that introduces it speaks of
# the equal-mass case.  Its coefficients are printed as decimals, which `@decimals` allows.
#
# As printed, the denominator has the dimension of ``M^{3/2}`` rather than ``M``, so
# Eq. (5) does not give a frequency, and the Schwarzschild frequency printed after it,
# ``π^{-1} (6M)^{-3/2}``, has the same error.  At the Schwarzschild ISCO, where ``r = 6M``
# and ``a_f = 0``, Eq. (4) gives ``Ω = 1/(6^{3/2} M)``, so the code divides by
# ``π \, 6^{3/2} M``.  Table 1 confirms the correction: with it, Eq. (5) reproduces the six
# frequencies of the table to within 0.75%.
@decimals @variable eq="5" f_ISCO_BKL =
    (0.8q^3 - 2.6q^2 + 2.8q + 1) * 1 / (π * 6^(3/2) * M)  # corrected

# Eqs. (9) and (11) write ``Ω_{\rm ISCO}`` for the orbital angular frequency at the ISCO,
# and solving ``f = Ω/π`` for it gives
# ```math
# Ω_{\rm ISCO} = π f_{\rm ISCO\,[BKL]} .
# ```
# Earlier versions of the package defined `ΩISCO` as ``2π f_{\rm ISCO\,[BKL]}``, which
# treated ``f`` as the orbital frequency and so doubled ``Ω``.
@variable Ω_ISCO = π * f_ISCO_BKL

#-
end # module HannaEtAl2008

@testitem "Hanna et al. (2008) upholds the contract of a reference module" setup = [
    ReferenceSamples, NonspinningStates
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits only binaries without spins on orbits without eccentricity, and
    # every state of the package allows spins, so the samples inside are made by
    # `nonspinning`, from a state without spins that the tests of the package's
    # expressions use.  The domain doesn't require a particular convention, so a sample in
    # ADM coordinates is inside too.  A binary with aligned spins and an eccentric binary
    # without spins are outside.
    using PostNewtonian: check_reference, HannaEtAl2008
    using .ReferenceSamples: aligned_spins, eccentric_nonspinning, harmonic, adm
    using .NonspinningStates: nonspinning

    @test isempty(
        check_reference(
            HannaEtAl2008,
            nonspinning() => harmonic,
            nonspinning(; M₁=1//2, M₂=1//2) => harmonic,
            nonspinning() => adm;
            outside=(aligned_spins => harmonic, eccentric_nonspinning => harmonic),
        ),
    )
end
