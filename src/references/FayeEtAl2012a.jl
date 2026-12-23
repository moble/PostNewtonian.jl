# # Faye et al. (2012a)
#
# [FayeEtAl2012a](@Citet) compute the mass quadrupole moment of a compact binary without
# spins through 3.5PN, and from it the (2,2) mode of the waveform for quasicircular orbits
# to the same order.  This page transcribes that mode, Eq. (6.5) of arXiv:1204.1043v2.

@formulas module FayeEtAl2012a

# ## Notation
#
# Section II defines the total mass ``m = m_1 + m_2`` and the symmetric mass ratio
# ``ν = m_1 m_2 / m^2``.
import PostNewtonian: ν

# Eqs. (2.1) define the orbital frequency ``ω``, and the text below them relates it to the
# orbital phase by ``ω = \dot{φ}``.  Section II defines
# ``\boldsymbol{n} = \boldsymbol{x}/r``, where
# ``\boldsymbol{x} = \boldsymbol{y}_1 - \boldsymbol{y}_2`` points from body 2 to body 1, and
# Fig. 1 shows the phase as the angle of ``\boldsymbol{n}`` from the first axis of the
# source's frame, which is also the origin of the observer's azimuth ``Φ``.  The phase is
# therefore measured to body 1.  Eq. (2.5) defines ``x = (G m ω / c^3)^{2/3}``.  The
# package's `x` is defined from half the frequency of the (2,2) mode, which differs from
# ``ω`` only at 4PN, beyond the terms of this page.
import PostNewtonian: x

# Eqs. (3.2) define the polarizations ``h_+`` and ``h_\times`` in the basis of the vectors
# ``\boldsymbol{P} = -\boldsymbol{e}_Φ`` and ``\boldsymbol{Q} = \boldsymbol{e}_Θ``, where
# ``(Θ, Φ)`` are the spherical angles of the direction to the observer, and ``Θ = π/2`` is
# the orbital plane.  Fig. 1 shows that ``\boldsymbol{P}`` points toward the ascending
# node.  Below Eqs. (3.2) the paper writes ``h \equiv h_+ - \mathrm{i} h_\times``, and
# Eq. (3.3) expands it as ``h = \sum_{\ell, m} h^{\ell, m} Y^{\ell, m}_{-2}(Θ, Φ)``, with
# the spin-weighted harmonics of [BlanchetEtAl2008](@citet), which the paper calls Paper I.
# In this basis ``h`` is the negative of the strain in the package's convention, so each
# mode here is the negative of the package's.  Footnote 5 notes the same difference of sign
# from [Kidder2007](@citet), whose modes have the package's sign.
#
# Section VI expands the modes in the phase of Eq. (6.1),
# ```math
# ψ = φ - \frac{2 G M ω}{c^3} \ln\left(\frac{ω}{ω_0}\right) ,
# ```
# where ``M`` is the ADM mass of Eq. (5.4) and ``ω_0`` is the constant of Eq. (6.2).  The
# package's `Φ`, which is not the azimuth ``Φ`` of Fig. 1, is this ``ψ``.  Eq. (6.4) factors
# each mode as
# ```math
# h^{\ell, m} = \frac{2 G m ν x}{R c^2} \sqrt{\frac{16π}{5}}
#   H^{\ell, m} e^{-\mathrm{i} m ψ} ,
# ```
# where ``R`` is the distance to the source.  This page gives the dimensionless
# ``H^{\ell, m}``, which the code writes as `H[ℓ, m]`, and the package applies the factor in
# front, the phase, and the sign where it assembles the strain.  The orders of the series
# are counted from that factor, so the term in ``x^{7/2}`` is of order 3.5PN.  The paper
# writes ``m`` both for the total mass and for the second index of a mode.  The code below
# never names the mass, so the index keeps its name.  Below Eq. (6.2) the paper writes
# ``γ_\text{E}`` for Euler's constant, which the code writes as `γₑ`.

# ## Domain
#
# Eq. (6.5) is the (2,2) mode of a binary without spins on a quasicircular orbit.  Its terms
# are the part of the mode that does not depend on the spins, so they hold for orbits
# without eccentricity, with the spins in any direction.  Other papers supply the terms that
# depend on the spins.
#
# Section VI writes the mode in terms of the gauge-invariant parameter ``x``, and the mode
# does not involve the spins, so the domain names neither coordinates nor spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The (2,2) mode
#
# Above Eq. (6.5), the paper says that the equation extends the 3PN result of Paper I for
# this mode, so only the term in ``x^{7/2}`` is new.
# [Eq. (328)](@ref Blanchet2013.Eq_328) of [Blanchet2013](@citet) collects the same
# equation, so the two pages check each other.
# [Eq. (6.5)](@id FayeEtAl2012a.Eq_6_5) gives the (2,2) mode through 3.5PN:
# ```math
# \begin{aligned}
# H^{2,2} &= 1 + x \left(-\frac{107}{42} + \frac{55}{42} ν\right) + 2 π x^{3/2}
#   + x^2 \left(-\frac{2173}{1512} - \frac{1069}{216} ν + \frac{2047}{1512} ν^2\right) \\
# &+ x^{5/2} \left(-\frac{107 π}{21} - 24 \, \mathrm{i} \, ν + \frac{34 π}{21} ν\right)
#   + x^3 \bigg(\frac{27027409}{646800} - \frac{856}{105} \, γ_\text{E}
#   + \frac{428 \, \mathrm{i} \, π}{105} + \frac{2 π^2}{3} \\
# &\qquad + \left(-\frac{278185}{33264} + \frac{41 π^2}{96}\right) ν
#   - \frac{20261}{2772} ν^2 + \frac{114635}{99792} ν^3
#   - \frac{428}{105} \ln (16 x)\bigg) \\
# &+ x^{7/2} \left(-\frac{2173 π}{756} + \left(-\frac{2495 π}{378}
#   + \frac{14333 \, \mathrm{i}}{162}\right) ν + \left(\frac{40 π}{27}
#   - \frac{4066 \, \mathrm{i}}{945}\right) ν^2\right) .
# \end{aligned}
# ```
@pn_expression eq="6_5" H[2, 2] = @pn_expansion(
    1 +
    x * (-107/42 + 55/42 * ν) +
    2π * x^(3/2) +
    x^2 * (-2173/1512 - 1069/216 * ν + 2047/1512 * ν^2) +
    x^(5/2) * (-107π/21 - 24im * ν + 34π/21 * ν) +
    x^3 * (
        27027409/646800 - 856/105 * γₑ + 428im * π / 105 + 2π^2/3 +
        (-278185/33264 + 41π^2/96)ν - 20261/2772 * ν^2 + 114635/99792 * ν^3 -
        428/105 * ln(16x)
    ) +
    x^(7/2) * (-2173π/756 + (-2495π/378 + 14333im/162)ν + (40π/27 - 4066im/945)ν^2)
)

# ## The other modes
#
# These terms do not depend on the spins, so they are the terms of a binary without spins,
# whose orbit stays in one plane.  For a planar orbit,
# [Eq. (3.13)](@id FayeEtAl2012a.Eq_3_13) relates each mode to the complex conjugate of the
# mode with the opposite ``m``:
# ```math
# h^{\ell, m}(φ) = (-1)^{\ell} \, \overline{h}^{\ell,-m}(φ) .
# ```
# The factor in front of ``H^{\ell, m}`` in Eq. (6.4) is real, and the phase
# ``e^{\mathrm{i} m ψ}`` of the mode with ``-m`` is the conjugate of the phase
# ``e^{-\mathrm{i} m ψ}`` of the mode with ``m``, so the amplitudes obey the same relation:
# ```math
# H^{\ell, m} = (-1)^{\ell} \, \overline{H}^{\ell,-m} .
# ```
# It gives the modes with ``m < 0``.  The paper gives no other mode, so this page adds
# nothing to the other modes.
## This generic expression provides values for all members not given explicitly above.
@pn_expression H[ℓ, m] = m < 0 ? @pn_expansion((-1)^ℓ * conj(H[ℓ, -m])) : 0

#-
end # module FayeEtAl2012a

@testitem "Faye et al. (2012a) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The terms of the (2,2) mode that don't depend on the spins hold for orbits without
    # eccentricity, with spins in any direction, and the domain doesn't require a particular
    # convention, so precessing binaries and a sample in ADM coordinates are inside, and an
    # eccentric binary is outside.  The modes are evaluated through `ℓ = 8`.
    using PostNewtonian: check_reference, FayeEtAl2012a
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            FayeEtAl2012a,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
