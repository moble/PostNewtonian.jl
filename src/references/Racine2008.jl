# # Racine (2008)
#
# [Racine2008](@Citet) completes the leading-order precession equations of a binary of
# spinning black holes with the torque that the companion exerts on each hole's quadrupole,
# and finds that the orbit-averaged equations then conserve a new quantity.  This page
# transcribes three results of Section II of arXiv:0803.1820v3: the quadrupole–monopole
# term of the precession of the spins, Damour's combination of the spins, and the
# precession of the Newtonian orbital angular momentum.

@formulas module Racine2008

# ## Notation
#
# The paper sets ``G = c = 1`` without saying so.  Its equations are leading terms, not
# series, so no definition has an expansion, and the package states the order of each term
# where it adds the term to the series of other papers.
#
# The text below Eq. (2.5) calls ``M_2`` the mass of body 2, and the text below Eqs. (2.8)
# defines ``μ = M_1 M_2 / (M_1 + M_2)``.  ``M`` is the total mass, as the text below
# Eq. (5.22) says.
import PostNewtonian: M₁, M₂, M, μ

# Below Eq. (2.6) the paper writes the spin of body 1 as
# ``S_1^i = χ_1 M_1^2 \hat{S}_1^i``, where ``χ_1`` is the dimensionless magnitude of the
# spin, so each spin is ``\boldsymbol{S}_A = M_A^2 \boldsymbol{χ}_A``, as in the package.
# The text below Eq. (2.10) defines
# ``\boldsymbol{S} = \boldsymbol{S}_1 + \boldsymbol{S}_2``.
import PostNewtonian: S⃗₁, S⃗₂, S⃗

# [Eq. (2.9)](@id Racine2008.Eq_2_9) defines the combination of the spins that Damour
# introduced in the 2PN Hamiltonian of spinning black holes:
# ```math
# \boldsymbol{S}_0 = \left(1 + \frac{M_2}{M_1}\right) \boldsymbol{S}_1
#   + \left(1 + \frac{M_1}{M_2}\right) \boldsymbol{S}_2 .
# ```
# It is the ``\boldsymbol{S}_0^+`` of Eq. (3.4) of [BuonannoEtAl2012](@citet) for black
# holes, for which the constants ``κ_1`` and ``κ_2`` of the spin-induced quadrupoles are 1.
# The paper's definition doesn't have such constants, so the module keeps it.
@variable eq="2_9" S⃗₀ = (1 + M₂/M₁)S⃗₁ + (1 + M₁/M₂)S⃗₂

# The text below Eq. (2.5) defines ``\hat{\boldsymbol{n}}`` as the unit vector from body 1
# to body 2, and ``r`` as the orbital separation.  The package's `n̂` points the other way,
# from body 2 to body 1, but every term below that contains ``\hat{\boldsymbol{n}}``
# contains it twice, so the module imports the package's `n̂`.  The text above Eq. (2.10)
# calls ``\boldsymbol{L}_N`` the Newtonian orbital angular momentum, which is the
# vocabulary's `L⃗_N`.  Footnote 4 takes the orbital angular momentum to be
# ``\boldsymbol{L}_N``, neglecting the post-Newtonian corrections that
# [Kidder1995](@citet) gives.  Kidder defines
# ``\boldsymbol{L}_N \equiv μ (\boldsymbol{x} \times \boldsymbol{v})``.
import PostNewtonian: r, n̂, L⃗_N

# ## Domain
#
# Eqs. (2.7) and (2.10) hold for orbits of any eccentricity, with the spins in any
# direction.  Their quadrupole–monopole terms come from the quadrupole of a Kerr black hole,
# Eq. (2.6), so they hold only for black holes, and the domain requires two of them.  They
# are the leading terms of the precession, and other papers supply the terms of higher
# order.
#
# The paper names neither coordinates nor spin variables, so the domain names neither.
iscompatible(binary, approximation) = isbinaryblackhole(binary)

# ## The precession of the spins
#
# [Eq. (2.7)](@id Racine2008.Eq_2_7) gives the quadrupole–monopole term of the precession
# of the first spin:
# ```math
# \frac{d\boldsymbol{S}_1}{dt} = \frac{3}{r^3} \frac{M_2}{M_1}
#   (\hat{\boldsymbol{n}} \cdot \boldsymbol{S}_1) \hat{\boldsymbol{n}}
#   \times \boldsymbol{S}_1 .
# ```
@pn_expression eq="2_7" Ṡ⃗₁ = 3/r^3 * M₂/M₁ * (n̂ ⋅ S⃗₁)n̂ × S⃗₁

# The paper names no precession vector, but Eqs. (2.8) write the whole precession of each
# spin as a vector crossed with that spin.  The package adds such vectors, so the module
# also gives the vector in front of ``\times \boldsymbol{S}_1`` in Eq. (2.7):
# ```math
# \boldsymbol{Ω}_1 = \frac{3}{r^3} \frac{M_2}{M_1}
#   (\hat{\boldsymbol{n}} \cdot \boldsymbol{S}_1) \hat{\boldsymbol{n}} .
# ```
@pn_expression Ω⃗₁ = 3/r^3 * M₂/M₁ * (n̂ ⋅ S⃗₁)n̂

# The paper prints the quadrupole–monopole term only for the first spin.  Eq. (2.8b) is
# Eq. (2.8a) with the labels of the bodies exchanged, and so is the term for the second
# spin:
# ```math
# \boldsymbol{Ω}_2 = \boldsymbol{Ω}_1 \big|_{1 \leftrightarrow 2} .
# ```
@pn_expression Ω⃗₂ = Ω⃗₁(swapped(binary))

# ## The precession of the orbit
#
# The paper derives the precession of the Newtonian orbital angular momentum from Eqs. (2.8)
# and the conservation of
# ``\boldsymbol{J} = \boldsymbol{L}_N + \boldsymbol{S}_1 + \boldsymbol{S}_2``, and
# [Eq. (2.10)](@id Racine2008.Eq_2_10) gives it as
# ```math
# \frac{d\boldsymbol{L}_N}{dt} = \frac{1}{r^3} \left[\left(\frac{1}{2} \boldsymbol{S}
#   + \frac{3}{2} \boldsymbol{S}_0\right) \times \boldsymbol{L}_N
#   + \frac{3μ}{M} (\hat{\boldsymbol{n}} \cdot \boldsymbol{S}_0) \hat{\boldsymbol{n}}
#   \times \boldsymbol{S}_0\right] .
# ```
# The second term is printed with the wrong sign.  The sum of Eqs. (2.8a) and (2.8b)
# contains the same term with the same sign, so ``d\boldsymbol{J}/dt`` vanishes only with
# the minus sign, which the code has.
@pn_expression eq="2_10" L̇⃗_N =
    1/r^3 * (
        (1/2 * S⃗ + 3/2 * S⃗₀) × L⃗_N -
        3μ/M * (n̂ ⋅ S⃗₀)n̂ × S⃗₀  # corrected
    )

# Section III averages Eqs. (2.8) and (2.10) over an orbit, and Eq. (3.2c), the average of
# Eq. (2.10), is printed with the same error:
# ```math
# \frac{d\boldsymbol{L}_N}{dt} = \frac{1}{2d^3} \left\{\boldsymbol{S}
#   + 3\left[1 + \frac{μ}{M}λ\right] \boldsymbol{S}_0\right\} \times \boldsymbol{L}_N ,
# ```
# where ``d \equiv a \sqrt{1 - e^2}`` for the semimajor axis ``a`` and the eccentricity
# ``e``, and Eq. (3.3) defines
# ``λ = \boldsymbol{L}_N \cdot \boldsymbol{S}_0 / |\boldsymbol{L}_N|^2``.  Conserving
# ``\boldsymbol{J}`` with Eqs. (3.2a) and (3.2b) requires the opposite sign in the bracket,
# and the average of the corrected Eq. (2.10) has that sign:
# ```math
# \frac{d\boldsymbol{L}_N}{dt} = \frac{1}{2d^3} \left\{\boldsymbol{S}
#   + 3\left[1 - \frac{μ}{M}λ\right] \boldsymbol{S}_0\right\} \times \boldsymbol{L}_N .
# ```
# The term in ``λ`` drops out of Eq. (3.4), which proves that ``λ`` is conserved, so the
# paper's main result holds with either sign.  The package does not use Eq. (3.2c), and the
# module has no code for it.
#
# The package takes only the second term of Eq. (2.10).  The first term agrees with the
# leading spin–orbit precession of the orbital plane, which other papers give, only on
# average over an orbit.  With the corrected sign, the second term is
# ```math
# \left(\frac{d\boldsymbol{L}_N}{dt}\right)_\mathrm{SS} = \frac{1}{r^3} \left[
#   - \frac{3μ}{M} (\hat{\boldsymbol{n}} \cdot \boldsymbol{S}_0) \hat{\boldsymbol{n}}
#   \times \boldsymbol{S}_0\right] .
# ```
@pn_expression eq="2_10_SS" L̇⃗_Nₛₛ = 1/r^3 * (-3μ/M * (n̂ ⋅ S⃗₀)n̂ × S⃗₀)  # corrected

#-
end # module Racine2008

@testitem "Racine (2008) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits two black holes on an orbit of any shape, with spins in any
    # direction, and doesn't require a particular convention, so precessing binaries and
    # samples in ADM coordinates or with the canonical spins are inside.  A binary with a
    # neutron star and a binary that doesn't store its bodies are outside.  The samples'
    # eccentric binary doesn't store its bodies either, so it can't show that eccentric
    # orbits are inside.  The samples' approximations supply the separation `r`, which
    # doesn't have a formula yet.
    using PostNewtonian: check_reference, Racine2008
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, with_star
    using .ReferenceSamples: without_bodies, harmonic, adm, canonical

    @test isempty(
        check_reference(
            Racine2008,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm,
            aligned_spins => canonical;
            outside=(without_bodies => harmonic, with_star => harmonic),
        ),
    )
end
