# # Kidder (1995)
#
# [Kidder1995](@Citet) computes the leading effects of the spin–orbit and spin–spin
# couplings on the motion of a compact binary and on the gravitational waves that it emits.
# This page transcribes three of the paper's results from arXiv:gr-qc/9506022v1: the
# precession of the spins and, for circular orbits, the separation through 2PN and its rate
# of change, whose 2PN term is only the spin–spin term.  Earlier versions of the package
# cited Eqs. (3.22d) and (3.22f), the spin–orbit terms of the waveform tensor at 1PN and
# 1.5PN, for the modes of precessing binaries.  The package takes those modes from
# [BoyleEtAl2014](@citet), whose spin–orbit terms at 1PN and 1.5PN agree with these two
# equations.

@formulas module Kidder1995

# ## Notation
#
# The paper uses units in which ``G = c = 1`` (Section I), and ``m_1`` and ``m_2`` are the
# masses of the bodies.
import PostNewtonian: M₁ as m₁, M₂ as m₂

# Each spin is the angular momentum of its body, with ``|\mathbf{S_A}| = χ_A m_A^2``
# (Section I), as the package's spins are.  Eq. (2.3) defines it about the center of mass
# that the covariant spin supplementary condition of Section II A fixes, and Appendix A
# discusses the alternatives.
import PostNewtonian: S⃗₁, S⃗₂

# Below Eq. (2.2f) the paper defines ``\mathbf{x} \equiv \mathbf{x_1} - \mathbf{x_2}``,
# ``\mathbf{v} = d\mathbf{x}/dt``, ``\mathbf{\hat n} \equiv \mathbf{x}/r``, and
# ``μ \equiv m_1 m_2/m``, where ``r = |\mathbf{x}|`` and ``m = m_1 + m_2`` (Section I), so
# ``\mathbf{\hat n}`` points from body 2 to body 1, as the package's `n̂` does.  An overdot
# denotes ``d/dt``.  Below Eq. (2.4) the paper defines the Newtonian orbital angular
# momentum ``\mathbf{L_N} \equiv μ (\mathbf{x \times v})``, which is the vocabulary's `L⃗_N`.
import PostNewtonian: r, n̂, L⃗_N

# ## Domain
#
# The formulas of Section II hold for orbits of any shape, with the spins in any direction.
# They omit the tidal effects and the quadrupoles that the spins induce, which Section I
# sets aside and other papers supply.
#
# Section III A says that the equations of motion are written in harmonic coordinates, and
# Section II A gives the spin–orbit terms for the covariant supplementary condition, so the
# domain names harmonic coordinates and spins of conserved norm under that condition.
iscompatible(binary, approximation) =
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ## The precession of the spins
#
# Eqs. (2.4) give the precession of the spins.  In each, the first term is due to the
# spin–orbit coupling, and the second and third are due to the spin–spin coupling, as the
# text below them says.  The paper does not print these equations as series, so no
# definition of this section has an expansion, and the package states the order of each
# term where it adds the term to the series of other papers.
# [Eq. (2.4a)](@id Kidder1995.Eq_2_4a) gives the precession of the first spin:
# ```math
# \begin{aligned}
# \mathbf{\dot S_1} = \frac{1}{r^3} \biggl\{ & (\mathbf{L_N \times S_1})(2 + \frac{3}{2}
#   \frac{m_2}{m_1}) - \mathbf{S_2 \times S_1} \\
# &+ 3(\mathbf{\hat n \cdot S_2}) \mathbf{\hat n \times S_1} \biggr\} .
# \end{aligned}
# ```
@pn_expression eq="2_4a" Ṡ⃗₁ =
    1/r^3 * (
        (L⃗_N × S⃗₁) * (2 + 3/2 * m₂/m₁) - S⃗₂ × S⃗₁ +
        3(n̂ ⋅ S⃗₂)n̂ × S⃗₁
    )

# [Eq. (2.4b)](@id Kidder1995.Eq_2_4b) gives the precession of the second spin:
# ```math
# \begin{aligned}
# \mathbf{\dot S_2} = \frac{1}{r^3} \biggl\{ & (\mathbf{L_N \times S_2})(2 + \frac{3}{2}
#   \frac{m_1}{m_2}) - \mathbf{S_1 \times S_2} \\
# &+ 3(\mathbf{\hat n \cdot S_1}) \mathbf{\hat n \times S_2} \biggr\} .
# \end{aligned}
# ```
@pn_expression eq="2_4b" Ṡ⃗₂ =
    1/r^3 * (
        (L⃗_N × S⃗₂) * (2 + 3/2 * m₁/m₂) - S⃗₁ × S⃗₂ +
        3(n̂ ⋅ S⃗₁)n̂ × S⃗₂
    )

# The paper gives no formula for the precession vectors, but below Eq. (2.5) it notes that
# Eqs. (2.4) have the form ``\mathbf{\dot S_A} = \mathbf{Ω_A \times S_A}``.  The package
# adds such vectors, so the module also gives the vector in front of ``\times \mathbf{S_1}``
# in each term of Eq. (2.4a):
# ```math
# \mathbf{Ω_1} = \frac{1}{r^3} \biggl\{ \mathbf{L_N} (2 + \frac{3}{2} \frac{m_2}{m_1})
#   - \mathbf{S_2} + 3(\mathbf{\hat n \cdot S_2}) \mathbf{\hat n} \biggr\} .
# ```
@pn_expression Ω⃗₁ = 1/r^3 * (L⃗_N * (2 + 3/2 * m₂/m₁) - S⃗₂ + 3(n̂ ⋅ S⃗₂)n̂)

# The vector in front of ``\times \mathbf{S_2}`` in each term of Eq. (2.4b) is
# ```math
# \mathbf{Ω_2} = \frac{1}{r^3} \biggl\{ \mathbf{L_N} (2 + \frac{3}{2} \frac{m_1}{m_2})
#   - \mathbf{S_1} + 3(\mathbf{\hat n \cdot S_1}) \mathbf{\hat n} \biggr\} .
# ```
@pn_expression Ω⃗₂ = 1/r^3 * (L⃗_N * (2 + 3/2 * m₁/m₂) - S⃗₁ + 3(n̂ ⋅ S⃗₁)n̂)

# The paper also notes below Eq. (2.5) that ``L_N/r^3 \approx ε (d/dt)`` and
# ``S_i/r^3 \approx ε^{3/2} (d/dt)``, where ``ε \approx v^2 \approx m/r`` is the expansion
# parameter of Section I, so the spin–spin terms stand half an order beyond the spin–orbit
# term.  The package takes the spin–orbit precession from [BoheEtAl2012](@citet), and from
# this paper only the spin–spin terms.  Those of the first spin are
# ```math
# (\mathbf{Ω_1})_{SS} = \frac{1}{r^3} \biggl\{ - \mathbf{S_2}
#   + 3(\mathbf{\hat n \cdot S_2}) \mathbf{\hat n} \biggr\} .
# ```
@pn_expression eq="2_4a_SS" Ω⃗₁ₛₛ = 1/r^3 * (-S⃗₂ + 3(n̂ ⋅ S⃗₂)n̂)

# Those of the second spin are
# ```math
# (\mathbf{Ω_2})_{SS} = \frac{1}{r^3} \biggl\{ - \mathbf{S_1}
#   + 3(\mathbf{\hat n \cdot S_1}) \mathbf{\hat n} \biggr\} .
# ```
@pn_expression eq="2_4b_SS" Ω⃗₂ₛₛ = 1/r^3 * (-S⃗₁ + 3(n̂ ⋅ S⃗₁)n̂)

# ## Circular orbits
#
# Section IV specializes the results to circular orbits.  Its formulas stand in a
# submodule, because their domain is narrower than that of Section II, and because in them
# ``r`` and ``\dot r`` are given by Eqs. (4.13) and (4.12) rather than by the binary.
module CircularOrbits

# ### Notation
#
# Section I defines the total mass ``m = m_1 + m_2``, and the text below Eq. (2.2f) defines
# ``η \equiv μ/m``, where ``μ \equiv m_1 m_2/m``.
import PostNewtonian: M₁ as m₁, M₂ as m₂, M as m, ν as η

# Below Eqs. (4.1) the paper defines the unit vectors
# ``\mathbf{\hat L_N} = \mathbf{L_N}/|\mathbf{L_N}|`` and
# ``\boldsymbol{\hat λ} = \mathbf{\hat L_N} \times \mathbf{\hat n}``, of which the first
# is the package's `ℓ̂`, and it defines the orbital angular velocity ``ω`` by
# ``\mathbf{v} = \dot r \mathbf{\hat n} + r ω \boldsymbol{\hat λ}``.  The package's `Ω` is
# half the frequency of the (2,2) mode, which differs from ``ω`` on a circular orbit only
# at 4PN, beyond the terms of this paper.
import PostNewtonian: ℓ̂ as L̂_N, Ω as ω

# Below Eq. (4.5) the paper writes ``\mathbf{S_A} = χ_A m_A^2 \mathbf{\hat s_A}``, so
# ``χ_A \mathbf{\hat s_A}`` is the package's `χ⃗₁` or `χ⃗₂`.
import PostNewtonian: χ⃗₁, χ⃗₂

# The paper prints no ``c``, so the submodule counts the orders of Eqs. (4.13) and (4.12)
# through the symbols in which they are expanded, with ``G`` and ``c`` restored.  The
# product ``mω`` is ``G m ω / c^3``, so it counts three powers of ``1/c``.
@variable mω::PNExpansionVariable{3} = G * m * ω / c^3

# ### Domain
#
# Section IV A shows that exactly circular orbits exist only when the spins are
# perpendicular to the orbital plane.  Kidder therefore averages the spin–orbit and
# spin–spin accelerations over an orbit, and defines a circular orbit by ``\dot r = 0`` and
# ``r ω^2 = -\langle \mathbf{\hat n \cdot a} \rangle``.  The formulas of Section IV hold for
# such orbits, with the spins in any direction, so the domain adds to the module's the
# restriction to orbits without eccentricity.
#
# The submodule names the same conventions as the module.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ### The separation
#
# [Eq. (4.13)](@id Kidder1995.Eq_4_13) gives the separation in terms of the orbital
# frequency:
# ```math
# \begin{aligned}
# (r/m) = (mω)^{-2/3} \Biggl\{ & 1 - \frac{1}{3}(3 - η)(mω)^{2/3}
#   - \frac{1}{3} \sum_{i = 1,2} \left[ χ_i (\mathbf{\hat L_N \cdot \hat s_i})
#   (2 \frac{m_i^2}{m^2} + 3η) \right] (mω) \\
# &+ \left[ η (\frac{19}{4} + \frac{1}{9} η) - \frac{1}{2} η χ_1 χ_2
#   \left[ (\mathbf{\hat s_1 \cdot \hat s_2}) - 3(\mathbf{\hat L_N \cdot \hat s_1})
#   (\mathbf{\hat L_N \cdot \hat s_2}) \right] \right] (mω)^{4/3} \Biggr\} .
# \end{aligned}
# ```
# The code multiplies both sides by ``m``.  It writes each ``χ_i \mathbf{\hat s_i}`` as the
# vector `χ⃗₁` or `χ⃗₂`, which, unlike ``\mathbf{\hat s_i}``, is defined when the spin
# vanishes, and it writes out the sum over ``i``.
@pn_expression eq="4_13" r =
    m * (mω)^(-2/3) * @pn_expansion(
        1 -
        1/3 * (3 - η) * (mω)^(2/3) -
        1/3 * ((L̂_N ⋅ χ⃗₁) * (2m₁^2/m^2 + 3η) + (L̂_N ⋅ χ⃗₂) * (2m₂^2/m^2 + 3η)) * mω +
        (
            η * (19/4 + 1/9 * η) -
            1/2 * η * ((χ⃗₁ ⋅ χ⃗₂) - 3(L̂_N ⋅ χ⃗₁) * (L̂_N ⋅ χ⃗₂))
        ) * (mω)^(4/3)
    )

# Eq. (4.12) below is a series in ``m/r``, which is ``G m / (r c^2)`` with ``G`` and ``c``
# restored, so ``r`` counts as ``c^2``, and ``m/r`` as two powers of ``1/c``.
c⁻¹exponent(::typeof(r)) = -2

# ### The rate of inspiral
#
# The paper obtains the rate of inspiral, ``\dot r = (dE/dt)/(dE/dr)``, by dividing the
# loss of energy of Eq. (4.10) by the derivative of the energy of Eq. (4.6).  This page
# puts the rate after Eq. (4.13), whose separation it uses.
# [Eq. (4.12)](@id Kidder1995.Eq_4_12) gives it as
# ```math
# \begin{aligned}
# \frac{dr}{dt} = -\frac{64}{5} η \left(\frac{m}{r}\right)^3 \Biggl\{ & 1
#   - \frac{1}{336} (1751 + 588η) \left(\frac{m}{r}\right)
#   - \Biggl[ \frac{7}{12} \sum_{i = 1,2} \biggl[ χ_i (\mathbf{\hat L_N \cdot \hat s_i})
#   (19 \frac{m_i^2}{m^2} + 15η) \Biggr] \\
# &- 4π \Biggr] \left(\frac{m}{r}\right)^{3/2}
#   - \frac{5}{48} η χ_1 χ_2 \left[ 59(\mathbf{\hat s_1 \cdot \hat s_2})
#   - 173(\mathbf{\hat L_N \cdot \hat s_1})(\mathbf{\hat L_N \cdot \hat s_2}) \right]
#   \left(\frac{m}{r}\right)^2 \Biggr\} .
# \end{aligned}
# ```
# The series has no nonspinning term at 2PN, because the paper's waveform, Eq. (3.21),
# stops at 1.5PN apart from its spin–spin term, and so does its loss of energy.  The code
# writes the spins and the sum as in Eq. (4.13).
@pn_expression eq="4_12" ṙ =
    -64/5 * η * (m/r)^3 * @pn_expansion(
        1 -
        1/336 * (1751 + 588η) * (m/r) -
        (
            7/12 * ((L̂_N ⋅ χ⃗₁) * (19m₁^2/m^2 + 15η) + (L̂_N ⋅ χ⃗₂) * (19m₂^2/m^2 + 15η)) -
            4π
        ) * (m/r)^(3/2) -
        5/48 * η * (59(χ⃗₁ ⋅ χ⃗₂) - 173(L̂_N ⋅ χ⃗₁) * (L̂_N ⋅ χ⃗₂)) * (m/r)^2
    )

#-
end # module CircularOrbits

#-
end # module Kidder1995

@testitem "Kidder (1995) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The paper treats orbits of any shape in Section II, and orbits without eccentricity in
    # Section IV, whose formulas stand in the submodule `CircularOrbits` with a domain of
    # their own.  In both, the spins may point in any direction, and the paper works in
    # harmonic coordinates with the covariant spins of conserved norm, so precessing
    # binaries are inside both domains, and ADM coordinates and the canonical spins are
    # outside both.  An eccentric binary is outside the submodule's domain.  It is inside
    # the module's, but the samples' eccentric binary stores only `v` and `Φ`, so it can't
    # be used there.  The samples' approximations supply the separation `r` of the
    # module's formulas, which doesn't have a formula yet; the submodule defines its own
    # `r`.
    using PostNewtonian: check_reference, Kidder1995
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm, canonical

    @test isempty(
        check_reference(
            Kidder1995,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(aligned_spins => adm, aligned_spins => canonical),
        ),
    )
    @test isempty(
        check_reference(
            Kidder1995.CircularOrbits,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(
                eccentric => harmonic, aligned_spins => adm, aligned_spins => canonical
            ),
        ),
    )
end
