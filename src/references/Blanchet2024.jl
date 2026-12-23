# # Blanchet (2024)
#
# [Blanchet2024](@Citet) presents the post-Newtonian theory of the motion of compact
# binaries and of the gravitational waves that they emit, in the 2024 revision of the review
# in Living Reviews in Relativity.  This page transcribes one of its results, from
# Section 3.4.3 of arXiv:1310.1528v6: the energy flux through 4.5PN of a binary without
# spins on a quasicircular orbit, Eq. (483).

@formulas module Blanchet2024

# ## Notation
#
# Section 3.2.4 defines the total mass ``m = m_1 + m_2``, which is the package's `M`, and
# the symmetric mass ratio ``ν \equiv μ/m \equiv m_1 m_2/(m_1 + m_2)^2``, Eq. (353).
import PostNewtonian: ν

# The paper writes ``G`` and ``c`` explicitly, and ``γ_\text{E}`` for Euler's constant,
# which the code writes as `γₑ`.  The introduction to Section 3.4 defines the flux
# ``\mathcal{F}`` as the power emitted in gravitational waves, so that the energy of the
# binary decreases as ``\mathrm{d}\mathrm{E}/\mathrm{d}t = -\mathcal{F}``, Eq. (447).
#
# Eq. (375) defines the frequency parameter ``x \equiv (G m Ω / c^3)^{2/3}`` from the
# orbital frequency ``Ω``.  The phase ``ψ`` of the waves, which Section 3.4.3 calls half
# the phase of the (2,2) mode, differs from the orbital phase ``ϕ`` by a logarithmic
# modulation due to the tails, Eq. (479), so its frequency
# ``Ω_\text{GW} = \mathrm{d}ψ/\mathrm{d}t`` differs from ``Ω`` at 4PN, Eq. (481).  The flux
# is computed in terms of the orbital ``x``, re-expressed by Eq. (482) in terms of
# ``x_\text{GW} = (G m Ω_\text{GW} / c^3)^{2/3}``, and printed with ``x_\text{GW}`` renamed
# ``x``.  The paper then balances it against the energy of Eq. (377), written as a function
# of the same ``x``, a step that [Trestini2025](@citet) has since justified.  The paper's
# ``ψ`` is the package's `Φ`, so the ``x`` of Eq. (483) is the package's `x` exactly,
# whereas the ``x`` of Eq. (375) agrees with it only through 3.5PN.
import PostNewtonian: x

# ## Domain
#
# Eq. (483) holds for orbits without eccentricity.  Its terms are the part of the flux that
# does not depend on the spins, so they hold for spinning binaries too, and other papers
# supply the terms of the spins.  The paper notes below the equation that the energy
# absorbed by the horizons of black holes is to be added separately.
#
# The review works in harmonic coordinates, but a remark below Eq. (483) says that the
# constants ``r_0``, ``r'_0``, and ``b_0`` of the intermediate steps cancel from the flux.
# The flux depends only on ``x`` and ``ν``, so the domain names neither coordinates nor spin
# variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The energy flux
#
# [Eq. (483)](@id Blanchet2024.Eq_483) gives the flux through 4.5PN.  It is the same
# equation as [Eq. (6.11)](@ref BlanchetEtAl2023c.Eq_6_11) of [BlanchetEtAl2023c](@citet).
# ```math
# \begin{aligned}
# \mathcal{F} &= \frac{32c^5}{5G} ν^2 x^5 \Biggl\{ 1
#   + \biggl(-\frac{1247}{336} - \frac{35}{12} ν\biggr) x + 4π x^{3/2} \\
# &\quad + \biggl(-\frac{44711}{9072} + \frac{9271}{504} ν + \frac{65}{18} ν^2\biggr) x^2
#   + \biggl(-\frac{8191}{672} - \frac{583}{24} ν\biggr) π x^{5/2} \\
# &\quad + \Biggl[\frac{6643739519}{69854400} + \frac{16}{3} π^2
#   - \frac{1712}{105} γ_\text{E} - \frac{856}{105} \ln(16\,x)
#   + \biggl(-\frac{134543}{7776} + \frac{41}{48} π^2\biggr) ν \\
# &\quad \qquad - \frac{94403}{3024} ν^2 - \frac{775}{324} ν^3\Biggr] x^3 \\
# &\quad + \biggl(-\frac{16285}{504} + \frac{214745}{1728} ν
#   + \frac{193385}{3024} ν^2\biggr) π x^{7/2} \\
# &\quad + \Biggl[-\frac{323105549467}{3178375200} + \frac{232597}{4410} γ_\text{E}
#   - \frac{1369}{126} π^2 + \frac{39931}{294} \ln 2 - \frac{47385}{1568} \ln 3 \\
# &\quad \qquad + \frac{232597}{8820} \ln x \\
# &\quad \qquad + \biggl(-\frac{1452202403629}{1466942400} + \frac{41478}{245} γ_\text{E}
#   - \frac{267127}{4608} π^2 + \frac{479062}{2205} \ln 2 + \frac{47385}{392} \ln 3 \\
# &\quad \qquad \qquad + \frac{20739}{245} \ln x\biggr) ν \\
# &\quad \qquad + \biggl(\frac{1607125}{6804} - \frac{3157}{384} π^2\biggr) ν^2
#   + \frac{6875}{504} ν^3 + \frac{5}{6} ν^4\Biggr] x^4 \\
# &\quad + \Biggl[\frac{265978667519}{745113600} - \frac{6848}{105} γ_\text{E}
#   - \frac{3424}{105} \ln(16\,x)
#   + \biggl(\frac{2062241}{22176} + \frac{41}{12} π^2\biggr) ν \\
# &\quad \qquad - \frac{133112905}{290304} ν^2 - \frac{3719141}{38016} ν^3\Biggr] π x^{9/2}
#   + \mathcal{O}\left(\frac{1}{c^{10}}\right) \Biggr\} .
# \end{aligned}
# ```
@pn_expression eq="483" ℱ =
    32c^5 / 5G * ν^2 * x^5 * @pn_expansion(
        1 +
        (-1247/336 - 35/12 * ν)x +
        4π * x^(3/2) +
        (-44711/9072 + 9271/504 * ν + 65/18 * ν^2)x^2 +
        (-8191/672 - 583/24 * ν)π * x^(5/2) +
        (
            6643739519/69854400 + 16/3 * π^2 - 1712/105 * γₑ - 856/105 * ln(16x) +
            (-134543/7776 + 41/48 * π^2)ν - 94403/3024 * ν^2 - 775/324 * ν^3
        )x^3 +
        (-16285/504 + 214745/1728 * ν + 193385/3024 * ν^2)π * x^(7/2) +
        (
            -323105549467/3178375200 + 232597/4410 * γₑ - 1369/126 * π^2 +
            39931/294 * ln(2) - 47385/1568 * ln(3) +
            232597/8820 * ln(x) +
            (
                -1452202403629/1466942400 + 41478/245 * γₑ - 267127/4608 * π^2 +
                479062/2205 * ln(2) + 47385/392 * ln(3) +
                20739/245 * ln(x)
            )ν +
            (1607125/6804 - 3157/384 * π^2)ν^2 + 6875/504 * ν^3 + 5/6 * ν^4
        )x^4 +
        (
            265978667519/745113600 - 6848/105 * γₑ - 3424/105 * ln(16x) +
            (2062241/22176 + 41/12 * π^2)ν - 133112905/290304 * ν^2 - 3719141/38016 * ν^3
        )π * x^(9/2)
    )

#-
end # module Blanchet2024

@testitem "Blanchet (2024) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any bodies on an orbit without eccentricity, with spins in any
    # direction, and doesn't require a particular convention, so precessing binaries,
    # binaries with neutron stars, and a sample in ADM coordinates are inside, and an
    # eccentric binary is outside.
    using PostNewtonian: check_reference, Blanchet2024
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, with_star, two_stars
    using .ReferenceSamples: eccentric, harmonic, adm

    @test isempty(
        check_reference(
            Blanchet2024,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            with_star => harmonic,
            two_stars => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
