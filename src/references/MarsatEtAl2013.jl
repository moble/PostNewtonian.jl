# # Marsat et al. (2013)
#
# [MarsatEtAl2013](@Citet) compute the 4PN spin–orbit terms that the tails of the
# gravitational waves add to the energy flux of a compact binary.  This page transcribes
# their main result for quasicircular orbits, from Section IV of arXiv:1307.6793v2: the
# part of the energy flux that is linear in the spins, through 4PN.  The first version of
# the paper prints the same equation.

@formulas module MarsatEtAl2013

# ## Notation
#
# Section III A defines the total mass ``m \equiv m_1 + m_2``, the symmetric mass ratio
# ``ν \equiv m_1 m_2 / m^2``, and the mass difference ``δm \equiv m_1 - m_2``.
import PostNewtonian: M₁ as m₁, M₂ as m₂, M as m, ν
@variable δm = m₁ - m₂

# Eq. (3.1) combines the spins as
# ```math
# \boldsymbol{S} \equiv \boldsymbol{S}_1 + \boldsymbol{S}_2 , \qquad
# \boldsymbol{Σ} \equiv \frac{m}{m_2} \boldsymbol{S}_2 - \frac{m}{m_1} \boldsymbol{S}_1 .
# ```
# Section III A takes the spins to be the variables of conserved norm that
# [BoheEtAl2012](@citet) define.  Each spin is ``c`` times the angular momentum of its body,
# ``S_A = G m_A^2 χ_A``, as the introduction explains, so no power of ``1/c`` is hidden in a
# spin.  Section III A also introduces the triad of the unit separation vector
# ``\boldsymbol{n}``, the unit normal ``\boldsymbol{\ell}`` to the orbital plane, and
# ``\boldsymbol{λ} = \boldsymbol{\ell} \times \boldsymbol{n}``.  The paper sets
# ``\boldsymbol{x} = r \boldsymbol{n}``, with ``\boldsymbol{x} \equiv \boldsymbol{y}_1 -
# \boldsymbol{y}_2``, so ``\boldsymbol{n}`` points from body 2 to body 1.  The normal points
# along ``\boldsymbol{n} \times \boldsymbol{v}``, where ``\boldsymbol{v} \equiv
# \boldsymbol{v}_1 - \boldsymbol{v}_2`` is the relative velocity.  The paper writes the
# components of a vector with subscripts, as in ``S_\ell = \boldsymbol{S} \cdot
# \boldsymbol{\ell}``.  This module imports them from the page of [BoheEtAl2012](@citet),
# where the spins are defined in the same way.
import ..BoheEtAl2012: Sₗ, Σₗ

# The same section defines the orbital frequency ``ω`` by ``\dot{\boldsymbol{n}} = ω
# \boldsymbol{λ}``, Eq. (3.3a), and Eq. (3.10) defines ``x \equiv (G m ω / c^3)^{2/3}``.
# The package defines `x` from half the frequency of the (2,2) mode.  Half that frequency
# differs from ``ω`` by a relative correction at 4PN, and since the terms of Eq. (4.9) begin
# at 1.5PN, the correction changes them only from 5.5PN, beyond the terms of this paper.
import PostNewtonian: x

# ## Domain
#
# Eq. (4.9) holds for orbits without eccentricity, with the spins in any direction: Section
# IV and Appendix A show that the effects of the precession cancel from the flux.  Its terms
# are the part of the flux that is linear in the spins, and other papers supply the rest.
#
# The paper works in harmonic coordinates (Sections I and II A), with the spins of conserved
# norm that [BoheEtAl2012](@citet) define (Section III A), so the domain names both.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ## The energy flux
#
# Eq. (2.1) defines the flux ``\mathcal{F}`` as the energy that the waves carry away per
# unit time.  Below Eq. (4.2) the paper marks the spin–orbit part of a quantity with the
# subscript S, which is written `ₛ` in the code.  The 4PN term of that part is the new
# result of the paper, and its other terms are those of earlier work.
# [Eq. (4.9)](@id MarsatEtAl2013.Eq_4_9) gives the spin–orbit part of the flux as
# ```math
# \begin{aligned}
# \mathop{\mathcal{F}}\limits_\text{S} &= \frac{32 c^5}{5 G} x^5 ν^2
#   \left(\frac{x^{3/2}}{G m^2}\right)
#   \Bigg\{ -4 S_\ell - \frac{5}{4} \frac{δm}{m} Σ_\ell \\
# &\qquad + x \left[\left(-\frac{9}{2} + \frac{272}{9} ν\right) S_\ell
#   + \left(-\frac{13}{16} + \frac{43}{4} ν\right) \frac{δm}{m} Σ_\ell\right] \\
# &\qquad + x^{3/2} \left[-16 π S_\ell - \frac{31 π}{6} \frac{δm}{m} Σ_\ell\right] \\
# &\qquad + x^2 \left[\left(\frac{476645}{6804} + \frac{6172}{189} ν
#   - \frac{2810}{27} ν^2\right) S_\ell
#   + \left(\frac{9535}{336} + \frac{1849}{126} ν - \frac{1501}{36} ν^2\right)
#   \frac{δm}{m} Σ_\ell\right] \\
# &\qquad + x^{5/2} \left[\left(-\frac{3485 π}{96} + \frac{13879 π}{72} ν\right) S_\ell
#   + \left(-\frac{7163 π}{672} + \frac{130583 π}{2016} ν\right) \frac{δm}{m}
#   Σ_\ell\right] \\
# &\qquad + \mathcal{O}\left(\frac{1}{c^6}\right) \Bigg\} .
# \end{aligned}
# ```
# The factor in front of the braces includes the ``x^{3/2}`` of the leading spin–orbit
# term, so the terms in the braces are of 1.5PN, 2.5PN, 3PN, 3.5PN, and 4PN order.  The
# factor in parentheses is typed inside the expansion, so that the series is counted from
# the Newtonian flux, as the flux without spins is, and the two can be added as they
# stand.  As the paper notes below the equation, the spin–orbit terms due to absorption by
# the horizons of black holes must be added to this result.
@pn_expression eq="4_9" ℱₛ =
    32c^5 / 5G * x^5 * ν^2 * @pn_expansion(
        (x^(3/2) / (G * m^2)) * (
            -4Sₗ - 5/4 * δm/m * Σₗ +
            x * ((-9/2 + 272/9 * ν)Sₗ + (-13/16 + 43/4 * ν)δm/m * Σₗ) +
            x^(3/2) * (-16π * Sₗ - 31π/6 * δm/m * Σₗ) +
            x^2 * (
                (476645/6804 + 6172/189 * ν - 2810/27 * ν^2)Sₗ +
                (9535/336 + 1849/126 * ν - 1501/36 * ν^2)δm/m * Σₗ
            ) +
            x^(5/2) * (
                (-3485π/96 + 13879π/72 * ν)Sₗ + (-7163π/672 + 130583π/2016 * ν)δm/m * Σₗ
            )
        )
    )

#-
end # module MarsatEtAl2013

@testitem "Marsat et al. (2013) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The paper treats orbits without eccentricity, with spins in any direction, in harmonic
    # coordinates and with the covariant spins of conserved norm, so precessing binaries
    # are inside, and eccentric binaries, ADM coordinates, and the canonical spins are
    # outside.
    using PostNewtonian: check_reference, MarsatEtAl2013
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm, canonical

    @test isempty(
        check_reference(
            MarsatEtAl2013,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic;
            outside=(
                eccentric => harmonic, aligned_spins => adm, aligned_spins => canonical
            ),
        ),
    )
end
