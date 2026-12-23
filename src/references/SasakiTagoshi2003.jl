# # Sasaki and Tagoshi (2003)
#
# [SasakiTagoshi2003](@Citet) review the analytic calculation, by the perturbation of a
# black hole, of the gravitational waves from a particle that orbits it.  This page
# transcribes only the Newtonian quadrupole luminosity, Eq. (156) of arXiv:gr-qc/0306120v1.
# [Fujita2012](@Citet) writes the flux of Appendix A relative to this luminosity,
# ``(dE/dt)_N``, but never gives its expression.  The only pointer in that paper is the
# statement in its Section 2 that it follows the notation of this review.

@formulas module SasakiTagoshi2003

# ## Notation
#
# The review uses units in which ``c = G = 1`` (end of Section 1).  Section 1.3 considers a
# particle of mass ``μ`` orbiting a black hole of mass ``M``, with ``μ \ll M``.  In that
# limit, ``M`` is the total mass and ``μ`` is the reduced mass, which are the package's `M`
# and `μ`.
import PostNewtonian: M, μ

# Section 5 defines the expansion parameter ``x \equiv (M Ω_φ)^{1/3}``, where ``Ω_φ`` is the
# orbital angular frequency of the particle.  For a circular orbit around a black hole, the
# orbital frequency is half the frequency of the (2,2) mode, from which the package defines
# its `v`, so ``x`` is the package's `v`.
import PostNewtonian: v as x

# ## Domain
#
# Eq. (156) is written for a circular orbit around a Schwarzschild black hole (Section 5.1).
# It does not involve the spins, so it holds for spinning binaries too, and the domain names
# no spin variables.  Its second form depends on the orbit only through the frequency, so
# the domain names no coordinates.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The Newtonian luminosity
#
# Eq. (155) gives the luminosity of a circular orbit relative to the Newtonian quadrupole
# luminosity, which [Eq. (156)](@id SasakiTagoshi2003.Eq_156) defines as
# ```math
# \left(\frac{dE}{dt}\right)_\mathrm{N} = \frac{32 μ^2 M^3}{5 r_0^5}
#   = \frac{32}{5} \left(\frac{μ}{M}\right)^2 x^{10} ,
# ```
# where ``r_0`` is the radius of the orbit in Schwarzschild coordinates.  The code types the
# second form, which names no coordinate.
@variable eq="156" Ė_N = 32/5 * (μ/M)^2 * x^10

#-
end # module SasakiTagoshi2003

@testitem "Sasaki and Tagoshi (2003) upholds the contract of a reference module" setup = [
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
    using PostNewtonian: check_reference, SasakiTagoshi2003
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            SasakiTagoshi2003,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
