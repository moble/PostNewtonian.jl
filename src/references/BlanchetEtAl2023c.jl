# # Blanchet et al. (2023c)
#
# [BlanchetEtAl2023c](@Citet) complete the gravitational waveform of a compact binary
# without spins at 4PN.  They compute the energy flux at 4PN for general orbits, and for
# quasicircular orbits they give the flux through 4.5PN, the (2,2) mode through 4PN, and
# the (2,0) mode to a relative precision of 1.5PN.  This page transcribes two of these
# results, from Section VI of arXiv:2304.11186v4: the flux, Eq. (6.11), and the (2,2)
# mode, Eq. (6.17).

@formulas module BlanchetEtAl2023c

# ## Notation
#
# Below Eq. (3.18) the paper defines the total mass ``m = m_1 + m_2``, and below Eq. (6.8)
# it recalls the symmetric mass ratio ``ν = m_1 m_2 / m^2``, which is the package's `ν`.
import PostNewtonian: ν

# Section VI B distinguishes two frequencies.  The orbital frequency ``ω = \dot{ϕ}`` is
# defined from the equations of motion by Eq. (5.2), and Eq. (5.4) defines
# ``y \equiv (G m ω / c^3)^{2/3}`` from it.  The half-phase ``ψ`` of the waves, which is
# half the phase of the (2,2) mode, differs from the orbital phase ``ϕ`` by a modulation
# due to the tails, Eq. (6.6):
# ```math
# ψ = ϕ - \frac{2 G \mathrm{M} \, ω}{c^3} \ln\left(\frac{ω}{ω_0}\right) ,
# ```
# where ``\mathrm{M}`` is the ADM mass, and the constant ``ω_0`` is related to the
# arbitrary constant ``b_0`` of the tails by
# ``c \, ω_0^{-1} = 4 b_0 \, \mathrm{e}^{γ_\text{E} - 11/12}``.  The frequency
# ``Ω = \dot{ψ}`` is half the frequency of the (2,2) mode, and Eq. (6.9) defines the
# parameter
# ```math
# x = \left(\frac{G m Ω}{c^3}\right)^{2/3} .
# ```
# By Eq. (6.10), ``x`` and ``y`` differ at 4PN.  The flux written in ``y`` contains
# ``b_0``, which cancels when the flux is written in ``x``, and the paper gives both results
# of this page in ``x``.  This ``x`` is exactly the package's `x`, because both are defined
# from half the frequency of the (2,2) mode, and the paper's ``ψ`` is the package's `Φ`.
import PostNewtonian: x

# Eq. (6.14) expands the polarizations in spin-weighted spherical harmonics of weight
# ``-2``,
# ```math
# h_+ - \mathrm{i} h_\times = \sum_{\ell=2}^{+\infty} \sum_{\mathrm{m}=-\ell}^{\ell}
#   h_{\ell \mathrm{m}} \, Y_{-2}^{\ell \mathrm{m}} ,
# ```
# with the conventions of [BlanchetEtAl2008](@citet) and of
# [FayeEtAl2012a](@citet).  In those conventions the polarizations are taken in a basis
# whose first vector points toward the ascending node, so this strain is the negative of
# the package's.  Eq. (6.15) factors each mode as
# ```math
# h_{\ell \mathrm{m}} = \frac{8 G m ν x}{c^2 R} \sqrt{\frac{π}{5}} \, H_{\ell \mathrm{m}} \,
#   \mathrm{e}^{-\mathrm{i} \mathrm{m} ψ} ,
# ```
# where ``R`` is the distance to the source.  This page gives the dimensionless
# ``H_{\ell \mathrm{m}}``, which the code writes as `H[ℓ, m]`, and the package applies the
# factor in front, the phase, and the sign where it assembles the strain.  The paper prints
# the second index of a mode as a roman ``\mathrm{m}``, beside the italic ``m`` of the
# mass.  The code never names the mass, so the index keeps its name.
#
# The paper writes ``G`` and ``c`` explicitly, and ``γ_\text{E}`` for Euler's constant,
# which the code writes as `γₑ`.  Footnote 1 says that a quantity of order
# ``\mathcal{O}(c^{-2n})`` is of order ``n``PN.  The series of the flux is counted from the
# factor in front of its braces, and the series of a mode from the factor of Eq. (6.15), so
# that in each the term in ``x^4`` is of order 4PN.

# ## Domain
#
# Eqs. (6.11) and (6.17) hold for orbits without eccentricity.  Their terms are the part of
# each quantity that does not depend on the spins, so they hold with the spins in any
# direction, and other papers supply the terms that do.
#
# The paper works in harmonic coordinates (Section I).  Section VI B notes that the scales
# ``r_0`` and ``r'_0`` disappear from the flux on quasicircular orbits, and that ``b_0``
# cancels once the flux is written in ``x``.  Below Eq. (6.17), Section VI C notes that
# ``r_0`` and ``b_0`` are absent from the (2,2) mode.  Both formulas are functions of ``x``
# and ``ν`` alone, so the domain names no coordinates.  They do not involve the spins, so
# the domain names no spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The energy flux
#
# Eq. (2.1) expresses the energy flux ``\mathcal{F}`` of the waves through the radiative
# moments, and Eq. (6.13) balances it against the binding energy as
# ``\dot{E}(x) = -\mathcal{F}(x)``.  Below Eq. (6.12) the paper notes that the energy
# absorbed by the horizons of black holes is to be added separately.
# [Eq. (6.11)](@id BlanchetEtAl2023c.Eq_6_11) gives the flux for quasicircular orbits
# through 4.5PN:
# ```math
# \begin{aligned}
# \mathcal{F} = \frac{32c^5}{5G} ν^2 x^5 \Biggl\{ & 1
#   + \biggl(-\frac{1247}{336} - \frac{35}{12} ν\biggr) x + 4π x^{3/2}
#   + \biggl(-\frac{44711}{9072} + \frac{9271}{504} ν + \frac{65}{18} ν^2\biggr) x^2
#   + \biggl(-\frac{8191}{672} - \frac{583}{24} ν\biggr) π x^{5/2} \\
# & + \Biggl[\frac{6643739519}{69854400} + \frac{16}{3} π^2 - \frac{1712}{105} γ_\text{E}
#   - \frac{856}{105} \ln(16\,x)
#   + \biggl(-\frac{134543}{7776} + \frac{41}{48} π^2\biggr) ν
#   - \frac{94403}{3024} ν^2 - \frac{775}{324} ν^3\Biggr] x^3 \\
# & + \biggl(-\frac{16285}{504} + \frac{214745}{1728} ν
#   + \frac{193385}{3024} ν^2\biggr) π x^{7/2} \\
# & + \Biggl[-\frac{323105549467}{3178375200} + \frac{232597}{4410} γ_\text{E}
#   - \frac{1369}{126} π^2 + \frac{39931}{294} \ln 2 - \frac{47385}{1568} \ln 3
#   + \frac{232597}{8820} \ln x \\
# & \qquad + \biggl(-\frac{1452202403629}{1466942400} + \frac{41478}{245} γ_\text{E}
#   - \frac{267127}{4608} π^2 + \frac{479062}{2205} \ln 2 + \frac{47385}{392} \ln 3
#   + \frac{20739}{245} \ln x\biggr) ν \\
# & \qquad + \biggl(\frac{1607125}{6804} - \frac{3157}{384} π^2\biggr) ν^2
#   + \frac{6875}{504} ν^3 + \frac{5}{6} ν^4\Biggr] x^4 \\
# & + \Biggl[\frac{265978667519}{745113600} - \frac{6848}{105} γ_\text{E}
#   - \frac{3424}{105} \ln(16\,x)
#   + \biggl(\frac{2062241}{22176} + \frac{41}{12} π^2\biggr) ν \\
# & \qquad - \frac{133112905}{290304} ν^2 - \frac{3719141}{38016} ν^3\Biggr] π x^{9/2}
#   + \mathcal{O}\bigl(x^5\bigr) \Biggr\} .
# \end{aligned}
# ```
# [Eq. (483)](@ref Blanchet2024.Eq_483) of [Blanchet2024](@citet) is the same equation, so
# the two pages check each other.
@pn_expression eq="6_11" ℱ =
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
            39931/294 * ln(2) - 47385/1568 * ln(3) + 232597/8820 * ln(x) +
            (
                -1452202403629/1466942400 + 41478/245 * γₑ - 267127/4608 * π^2 +
                479062/2205 * ln(2) + 47385/392 * ln(3) + 20739/245 * ln(x)
            )ν +
            (1607125/6804 - 3157/384 * π^2)ν^2 + 6875/504 * ν^3 + 5/6 * ν^4
        )x^4 +
        (
            265978667519/745113600 - 6848/105 * γₑ - 3424/105 * ln(16x) +
            (2062241/22176 + 41/12 * π^2)ν -
            133112905/290304 * ν^2 - 3719141/38016 * ν^3
        )π * x^(9/2)
    )

# ## The (2,2) mode
#
# Section VI C notes that every mode was known through 3.5PN, so only the term in ``x^4``
# of Eq. (6.17) is new.  [Eq. (6.5)](@ref FayeEtAl2012a.Eq_6_5) of [FayeEtAl2012a](@citet)
# and [Eq. (328)](@ref Blanchet2013.Eq_328) of [Blanchet2013](@citet) print the same terms
# through 3.5PN, so the three pages check each other.
# [Eq. (6.17)](@id BlanchetEtAl2023c.Eq_6_17) gives the (2,2) mode through 4PN:
# ```math
# \begin{aligned}
# H_{2,2} &= 1 + \biggl(-\frac{107}{42} + \frac{55}{42} ν\biggr) x + 2 π x^{3/2}
#   + \biggl(-\frac{2173}{1512} - \frac{1069}{216} ν + \frac{2047}{1512} ν^2\biggr) x^2
#   + \left[-\frac{107 π}{21} + \left(\frac{34 π}{21} - 24 \, \mathrm{i}\right) ν\right]
#   x^{5/2} \\
# &\qquad + \Biggl[\frac{27027409}{646800} - \frac{856}{105} \, γ_\text{E}
#   + \frac{428 \, \mathrm{i} \, π}{105} + \frac{2 π^2}{3}
#   + \biggl(-\frac{278185}{33264} + \frac{41 π^2}{96}\biggr) ν
#   - \frac{20261}{2772} ν^2 + \frac{114635}{99792} ν^3
#   - \frac{428}{105} \ln(16 x)\Biggr] x^3 \\
# &\qquad + \Biggl[-\frac{2173 π}{756} + \biggl(-\frac{2495 π}{378}
#   + \frac{14333 \, \mathrm{i}}{162}\biggr) ν + \biggl(\frac{40 π}{27}
#   - \frac{4066 \, \mathrm{i}}{945}\biggr) ν^2\Biggr] x^{7/2} \\
# &\qquad + \Biggl[-\frac{846557506853}{12713500800} + \frac{45796}{2205} γ_\text{E}
#   - \frac{22898}{2205} \mathrm{i} π - \frac{107}{63} π^2
#   + \frac{22898}{2205} \ln(16x) \\
# &\qquad \qquad + \biggl(-\frac{336005827477}{4237833600} + \frac{15284}{441} γ_\text{E}
#   - \frac{219314}{2205} \mathrm{i} π - \frac{9755}{32256} π^2
#   + \frac{7642}{441} \ln(16x)\biggr) ν \\
# &\qquad \qquad + \biggl(\frac{256450291}{7413120} - \frac{1025}{1008} π^2\biggr) ν^2
#   - \frac{81579187}{15567552} ν^3 + \frac{26251249}{31135104} ν^4\Biggr] x^4
#   + \mathcal{O}\bigl(x^{9/2}\bigr) .
# \end{aligned}
# ```
@pn_expression eq="6_17" H[2, 2] = @pn_expansion(
    1 +
    (-107/42 + 55/42 * ν)x +
    2π * x^(3/2) +
    (-2173/1512 - 1069/216 * ν + 2047/1512 * ν^2)x^2 +
    (-107π/21 + (34π/21 - 24im)ν)x^(5/2) +
    (
        27027409/646800 - 856/105 * γₑ + 428im * π / 105 + 2π^2/3 +
        (-278185/33264 + 41π^2/96)ν - 20261/2772 * ν^2 + 114635/99792 * ν^3 -
        428/105 * ln(16x)
    )x^3 +
    (-2173π/756 + (-2495π/378 + 14333im/162)ν + (40π/27 - 4066im/945)ν^2)x^(7/2) +
    (
        -846557506853/12713500800 + 45796/2205 * γₑ - 22898/2205 * im * π -
        107/63 * π^2 + 22898/2205 * ln(16x) +
        (
            -336005827477/4237833600 + 15284/441 * γₑ - 219314/2205 * im * π -
            9755/32256 * π^2 + 7642/441 * ln(16x)
        )ν +
        (256450291/7413120 - 1025/1008 * π^2)ν^2 - 81579187/15567552 * ν^3 +
        26251249/31135104 * ν^4
    )x^4
)

# ## The other modes
#
# The paper also gives the (2,0) mode to a relative precision of 1.5PN, in Eq. (6.19),
# whose term at 1.5PN vanishes.  Below Eq. (6.20) it notes that this mode agrees with
# [Eq. (4.3a)](@ref Favata2008.Eq_4_3a) of [Favata2008](@citet), whose page transcribes the
# mode through 3PN.  This page leaves the (2,0) mode to that page, and adds nothing to any
# mode other than (2,±2).
# Below Eq. (6.15) the paper gives the modes with negative ``\mathrm{m}`` by
# ```math
# H_{\ell,-\mathrm{m}} = (-)^\ell \, \overline{H}_{\ell \mathrm{m}} ,
# ```
# where the bar denotes the complex conjugate.
## This generic expression provides values for all members not given explicitly above.
@pn_expression H[ℓ, m] = m < 0 ? @pn_expansion((-1)^ℓ * conj(H[ℓ, -m])) : 0

#-
end # module BlanchetEtAl2023c

@testitem "Blanchet et al. (2023c) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit without eccentricity and doesn't require a particular
    # convention, so precessing binaries and a sample in ADM coordinates are inside, and an
    # eccentric binary is outside.  The modes are evaluated through `ℓ = 8`.
    using PostNewtonian: check_reference, BlanchetEtAl2023c
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            BlanchetEtAl2023c,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
