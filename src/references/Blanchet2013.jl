# # Blanchet (2013)
#
# [Blanchet2013](@Citet) reviews the post-Newtonian theory of the gravitational waves
# emitted by compact binaries.  This page transcribes two of its results for circular orbits
# of bodies without spins: the binding energy through 3PN, from Section 7.4, and the
# amplitudes of the modes of the strain, from Section 9.5.  The modes with ``\ell \leq 6``
# are given through 3PN, the (2,2) mode through 3.5PN, and every other mode at its leading
# order.  The page follows arXiv:1310.1528v2, the version published in Living Reviews in
# Relativity in 2014, and its numbering of the equations.  Version 4, of 2016, adds the
# 3.5PN terms of the (3,3) and (3,1) modes from [FayeEtAl2014](@citet), whose page
# transcribes them, and otherwise prints the same equations.

@formulas module Blanchet2013

# ## Notation
#
# Section 7.3 defines the total mass ``m = m_1 + m_2``, the relative difference of the
# masses ``Δ = (m_1 - m_2)/m``, the reduced mass ``μ = m_1 m_2/m``, the symmetric mass ratio
# ``ν = μ/m`` of Eq. (215), and the ratios ``X_1 = m_1/m`` and ``X_2 = m_2/m``.  The masses
# keep the package's names `M₁`, `M₂`, and `M` here, because ``m`` also names the azimuthal
# number of a mode.
import PostNewtonian: M₁, M₂, M, μ, ν, δ as Δ
@variable X₁ = M₁ / M
@variable X₂ = M₂ / M

# Below Eqs. (304), Section 9.1 defines the function
# ``σ_\ell(ν) \equiv X_2^{\ell-1} + (-)^\ell X_1^{\ell-1}``, which Eqs. (330) use.
@variable σ[ℓ] = X₂^(ℓ - 1) + (-1)^ℓ * X₁^(ℓ - 1)

# Eq. (230) defines ``x \equiv (G m Ω / c^3)^{2/3}`` from the orbital frequency ``Ω``.  The
# package defines `x` from half the frequency of the (2,2) mode, which differs from ``Ω``
# only at 4PN, beyond the terms of this page.
import PostNewtonian: x

# Eqs. (69) define the polarizations ``h_+`` and ``h_\times`` with two unit vectors
# ``\mathbf{P}`` and ``\mathbf{Q}`` transverse to the direction of propagation
# ``\mathbf{N}``, and Eq. (71) expands ``h_+ - \mathrm{i} h_\times`` in spin-weighted
# harmonics of weight ``-2``, with coefficients ``h^{\ell, m}``.  Section 9.4 makes
# ``(\mathbf{N}, \mathbf{P}, \mathbf{Q})`` right-handed, with ``\mathbf{P}`` pointing toward
# the ascending node.  In that basis ``h_+ - \mathrm{i} h_\times`` is the negative of the
# strain in the package's convention, so each ``h^{\ell, m}`` of the paper is the negative
# of the package's mode with the same indices.  Eq. (327) factors each mode as
# ```math
# h^{\ell, m} = \frac{2 G m ν x}{R c^2} \sqrt{\frac{16π}{5}} \,
#   \mathcal{H}^{\ell, m} e^{-\mathrm{i} m ψ} ,
# ```
# where ``R`` is the distance to the source.  This page transcribes the amplitudes
# ``\mathcal{H}^{\ell, m}``, and the package applies the factor, the phase, and the sign
# where it assembles the strain.  Every order on this page is counted from the factor of
# Eq. (327), which is the same for all modes, so the term in ``x^{1/2}`` of
# ``\mathcal{H}^{2,1}`` is of order 0.5PN.  The paper writes ``m`` for both the total mass
# and the index of a mode.  No definition on this page uses the mass, so the indices keep
# the names ``\ell`` and ``m``.
#
# The phase is the one "distorted by tails" of Eq. (321),
# ```math
# ψ \equiv φ - \frac{2 G \mathrm{M} Ω}{c^3} \ln\left(\frac{Ω}{Ω_0}\right) ,
# ```
# in which ``\mathrm{M}`` is the ADM mass and ``Ω_0`` is an arbitrary constant.  Section 9.3
# measures the orbital phase ``φ`` from the ascending node to the separation of the bodies,
# which Section 7.3 defines as ``\mathbf{x} \equiv \mathbf{y}_1 - \mathbf{y}_2``, pointing
# toward body 1.  The package's `Φ` is ``ψ``, not ``φ``.

# ## Domain
#
# The energy and the modes of this page are those of circular orbits of bodies without
# spins.  Their terms are the part of each quantity that does not depend on the spins, so
# they hold for binaries with any spins on orbits without eccentricity.
#
# The review works in harmonic coordinates and verifies, below its 3PN equations of motion,
# that the gauge constants cancel from its final results, which depend on the frequency only
# through the gauge-invariant ``x``.  The formulas here do not involve the spins, so the
# domain names neither coordinates nor spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The binding energy
#
# [Eq. (232)](@id Blanchet2013.Eq_232) gives the energy of circular orbits in terms of
# ``x``:
# ```math
# \begin{aligned}
# E &= -\frac{μ c^2 x}{2} \biggl\{ 1 + \left(-\frac{3}{4} - \frac{1}{12} ν\right) x
#   + \left(-\frac{27}{8} + \frac{19}{8} ν - \frac{1}{24} ν^2\right) x^2 \\
# &\qquad \quad + \left(-\frac{675}{64} + \left[\frac{34445}{576}
#   - \frac{205}{96} π^2\right] ν - \frac{155}{96} ν^2 - \frac{35}{5184} ν^3\right) x^3
#   \biggr\} + \mathcal{O}\left(\frac{1}{c^8}\right) .
# \end{aligned}
# ```
# The paper notes below it that there is no term of order ``x^{7/2}``, so the result holds
# through 3.5PN.  Eq. (233) repeats these terms and extends them to 5PN, with a coefficient
# ``e_4(ν)``, which Eq. (236) gives, and a coefficient ``e_5(ν)``, which the paper leaves
# open.  The package takes only the terms through 3PN from this paper, so this page types
# Eq. (232).
@pn_expression eq="232" E =
    -μ * c^2 * x / 2 * @pn_expansion(
        1 +
        (-3/4 - 1/12 * ν)x +
        (-27/8 + 19/8 * ν - 1/24 * ν^2)x^2 +
        (-675/64 + (34445/576 - 205/96 * π^2)ν - 155/96 * ν^2 - 35/5184 * ν^3)x^3
    )

# ## The modes
#
# [Eq. (6.5)](@ref FayeEtAl2012a.Eq_6_5) of [FayeEtAl2012a](@citet) and
# [Eq. (6.17)](@ref BlanchetEtAl2023c.Eq_6_17) of [BlanchetEtAl2023c](@citet) print the same
# terms of the (2,2) mode through 3.5PN, so the three pages check each other.
# [Eq. (328)](@id Blanchet2013.Eq_328) gives the (2,2) mode through 3.5PN:
# ```math
# \begin{aligned}
# \mathcal{H}^{2,2} &= 1 + x \left(-\frac{107}{42} + \frac{55}{42} ν\right) + 2 π x^{3/2}
#   + x^2 \left(-\frac{2173}{1512} - \frac{1069}{216} ν + \frac{2047}{1512} ν^2\right) \\
# &+ x^{5/2} \left(-\frac{107 π}{21} - 24 \mathrm{i} ν + \frac{34 π}{21} ν\right)
#   + x^3 \bigg(\frac{27027409}{646800} - \frac{856}{105} γ_\text{E}
#   + \frac{428 π}{105} \mathrm{i} + \frac{2 π^2}{3} \\
# &\qquad + \left(-\frac{278185}{33264} + \frac{41 π^2}{96}\right) ν
#   - \frac{20261}{2772} ν^2 + \frac{114635}{99792} ν^3
#   - \frac{428}{105} \ln(16 x)\bigg) \\
# &+ x^{7/2} \left(-\frac{2173 π}{756} + \left(-\frac{2495 π}{378}
#   + \frac{14333}{162} \mathrm{i}\right) ν + \left(\frac{40 π}{27}
#   - \frac{4066}{945} \mathrm{i}\right) ν^2\right)
#   + \mathcal{O}\left(\frac{1}{c^8}\right) .
# \end{aligned}
# ```
@pn_expression eq="328" ℋ[2, 2] = @pn_expansion(
    1 +
    x * (-107/42 + 55/42 * ν) +
    2π * x^(3/2) +
    x^2 * (-2173/1512 - 1069/216 * ν + 2047/1512 * ν^2) +
    x^(5/2) * (-107π/21 - 24im * ν + 34π/21 * ν) +
    x^3 * (
        27027409/646800 - 856/105 * γₑ + 428π/105 * im + 2π^2/3 +
        (-278185/33264 + 41π^2/96)ν - 20261/2772 * ν^2 + 114635/99792 * ν^3 -
        428/105 * ln(16x)
    ) +
    x^(7/2) * (
        -2173π/756 + (-2495π/378 + 14333/162 * im)ν + (40π/27 - 4066/945 * im)ν^2
    )
)

# Eqs. (329) give the other modes with ``\ell \leq 6``, to the precision that the waveform
# needs at 3PN.  Version 4 moves ``\mathcal{H}^{3,3}`` and ``\mathcal{H}^{3,1}``, with their
# 3.5PN terms, to Eqs. (328b) and (328c), and relabels the rest of Eqs. (329); the letters
# below are those of version 2.  [Eq. (329a)](@id Blanchet2013.Eq_329a) gives the (2,1)
# mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{2,1} &= \frac{\mathrm{i}}{3} Δ \bigg[x^{1/2}
#   + x^{3/2} \left(-\frac{17}{28} + \frac{5 ν}{7}\right)
#   + x^2 \left(π + \mathrm{i} \left(-\frac{1}{2} - 2 \ln 2\right)\right) \\
# &+ x^{5/2} \left(-\frac{43}{126} - \frac{509 ν}{126} + \frac{79 ν^2}{168}\right)
#   + x^3 \bigg(-\frac{17 π}{28} + \frac{3 π ν}{14} \\
# &+ \mathrm{i} \left(\frac{17}{56} + ν \left(-\frac{353}{28} - \frac{3 \ln 2}{7}\right)
#   + \frac{17 \ln 2}{14}\right)\bigg)\bigg] + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329a" ℋ[2, 1] =
    im/3 * Δ * @pn_expansion(
        x^(1/2) +
        x^(3/2) * (-17/28 + 5ν/7) +
        x^2 * (π + im * (-1/2 - 2ln(2))) +
        x^(5/2) * (-43/126 - 509ν/126 + 79ν^2/168) +
        x^3 * (
            -17π/28 + 3π * ν / 14 +
            im * (17/56 + ν * (-353/28 - 3ln(2)/7) + 17ln(2)/14)
        )
    )

# [Eq. (329b)](@id Blanchet2013.Eq_329b) gives the (2,0) mode:
# ```math
# \mathcal{H}^{2,0} = -\frac{5}{14 \sqrt{6}} + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329b" ℋ[2, 0] = -5/(14√6)

# [Eq. (329c)](@id Blanchet2013.Eq_329c) gives the (3,3) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{3,3} &= -\frac{3 \mathrm{i}}{4} \sqrt{\frac{15}{14}} Δ \bigg[x^{1/2}
#   + x^{3/2} (-4 + 2 ν)
#   + x^2 \left(3 π + \mathrm{i} \left(-\frac{21}{5} + 6 \ln(3/2)\right)\right) \\
# &+ x^{5/2} \left(\frac{123}{110} - \frac{1838 ν}{165} + \frac{887 ν^2}{330}\right)
#   + x^3 \bigg(-12 π + \frac{9 π ν}{2} \\
# &+ \mathrm{i} \left(\frac{84}{5} - 24 \ln(3/2)
#   + ν \left(-\frac{48103}{1215} + 9 \ln(3/2)\right)\right)\bigg)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329c" ℋ[3, 3] =
    -3im/4 * √(15/14) * Δ * @pn_expansion(
        x^(1/2) +
        x^(3/2) * (-4 + 2ν) +
        x^2 * (3π + im * (-21/5 + 6ln(3/2))) +
        x^(5/2) * (123/110 - 1838ν/165 + 887ν^2/330) +
        x^3 * (
            -12π + 9π * ν / 2 +
            im * (84/5 - 24ln(3/2) + ν * (-48103/1215 + 9ln(3/2)))
        )
    )

# [Eq. (329d)](@id Blanchet2013.Eq_329d) gives the (3,2) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{3,2} &= \frac{1}{3} \sqrt{\frac{5}{7}} \bigg[x (1 - 3 ν)
#   + x^2 \left(-\frac{193}{90} + \frac{145 ν}{18} - \frac{73 ν^2}{18}\right)
#   + x^{5/2} \left(2 π - 6 π ν + \mathrm{i} \left(-3 + \frac{66 ν}{5}\right)\right) \\
# &+ x^3 \left(-\frac{1451}{3960} - \frac{17387 ν}{3960} + \frac{5557 ν^2}{220}
#   - \frac{5341 ν^3}{1320}\right)\bigg] + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329d" ℋ[3, 2] =
    1/3 * √(5/7) * @pn_expansion(
        x * (1 - 3ν) +
        x^2 * (-193/90 + 145ν/18 - 73ν^2/18) +
        x^(5/2) * (2π - 6π * ν + im * (-3 + 66ν/5)) +
        x^3 * (-1451/3960 - 17387ν/3960 + 5557ν^2/220 - 5341ν^3/1320)
    )

# [Eq. (329e)](@id Blanchet2013.Eq_329e) gives the (3,1) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{3,1} &= \frac{\mathrm{i}}{12 \sqrt{14}} Δ \bigg[x^{1/2}
#   + x^{3/2} \left(-\frac{8}{3} - \frac{2 ν}{3}\right)
#   + x^2 \left(π + \mathrm{i} \left(-\frac{7}{5} - 2 \ln 2\right)\right) \\
# &+ x^{5/2} \left(\frac{607}{198} - \frac{136 ν}{99} - \frac{247 ν^2}{198}\right)
#   + x^3 \bigg(-\frac{8 π}{3} - \frac{7 π ν}{6} \\
# &+ \mathrm{i} \left(\frac{56}{15} + \frac{16 \ln 2}{3}
#   + ν \left(-\frac{1}{15} + \frac{7 \ln 2}{3}\right)\right)\bigg)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329e" ℋ[3, 1] =
    im/(12√14) * Δ * @pn_expansion(
        x^(1/2) +
        x^(3/2) * (-8/3 - 2ν/3) +
        x^2 * (π + im * (-7/5 - 2ln(2))) +
        x^(5/2) * (607/198 - 136ν/99 - 247ν^2/198) +
        x^3 * (
            -8π/3 - 7π * ν / 6 +
            im * (56/15 + 16ln(2)/3 + ν * (-1/15 + 7ln(2)/3))
        )
    )

# [Eq. (329f)](@id Blanchet2013.Eq_329f) gives the (3,0) mode:
# ```math
# \mathcal{H}^{3,0} = -\frac{2}{5} \mathrm{i} \sqrt{\frac{6}{7}} x^{5/2} ν
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
# The paper prints no brackets here, so the whole printed term is the expansion.
@pn_expression eq="329f" ℋ[3, 0] = @pn_expansion(-2/5 * im * √(6/7) * x^(5/2) * ν)

# [Eq. (329g)](@id Blanchet2013.Eq_329g) gives the (4,4) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{4,4} &= -\frac{8}{9} \sqrt{\frac{5}{7}} \bigg[x (1 - 3 ν)
#   + x^2 \left(-\frac{593}{110} + \frac{1273 ν}{66} - \frac{175 ν^2}{22}\right) \\
# &+ x^{5/2} \left(4 π - 12 π ν + \mathrm{i} \left(-\frac{42}{5}
#   + ν \left(\frac{1193}{40} - 24 \ln 2\right) + 8 \ln 2\right)\right) \\
# &+ x^3 \left(\frac{1068671}{200200} - \frac{1088119 ν}{28600}
#   + \frac{146879 ν^2}{2340} - \frac{226097 ν^3}{17160}\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329g" ℋ[4, 4] =
    -8/9 * √(5/7) * @pn_expansion(
        x * (1 - 3ν) +
        x^2 * (-593/110 + 1273ν/66 - 175ν^2/22) +
        x^(5/2) * (4π - 12π * ν + im * (-42/5 + ν * (1193/40 - 24ln(2)) + 8ln(2))) +
        x^3 * (1068671/200200 - 1088119ν/28600 + 146879ν^2/2340 - 226097ν^3/17160)
    )

# [Eq. (329h)](@id Blanchet2013.Eq_329h) gives the (4,3) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{4,3} &= -\frac{9 \mathrm{i}}{4 \sqrt{70}} Δ \bigg[x^{3/2} (1 - 2 ν)
#   + x^{5/2} \left(-\frac{39}{11} + \frac{1267 ν}{132} - \frac{131 ν^2}{33}\right) \\
# &+ x^3 \left(3 π - 6 π ν + \mathrm{i} \left(-\frac{32}{5}
#   + ν \left(\frac{16301}{810} - 12 \ln(3/2)\right) + 6 \ln(3/2)\right)\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329h" ℋ[4, 3] =
    -9im/(4√70) * Δ * @pn_expansion(
        x^(3/2) * (1 - 2ν) +
        x^(5/2) * (-39/11 + 1267ν/132 - 131ν^2/33) +
        x^3 * (3π - 6π * ν + im * (-32/5 + ν * (16301/810 - 12ln(3/2)) + 6ln(3/2)))
    )

# [Eq. (329i)](@id Blanchet2013.Eq_329i) gives the (4,2) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{4,2} &= \frac{1}{63} \sqrt{5} \bigg[x (1 - 3 ν)
#   + x^2 \left(-\frac{437}{110} + \frac{805 ν}{66} - \frac{19 ν^2}{22}\right)
#   + x^{5/2} \bigg(2 π - 6 π ν \\
# &+ \mathrm{i} \left(-\frac{21}{5} + \frac{84 ν}{5}\right)\bigg)
#   + x^3 \left(\frac{1038039}{200200} - \frac{606751 ν}{28600}
#   + \frac{400453 ν^2}{25740} + \frac{25783 ν^3}{17160}\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329i" ℋ[4, 2] =
    1/63 * √5 * @pn_expansion(
        x * (1 - 3ν) +
        x^2 * (-437/110 + 805ν/66 - 19ν^2/22) +
        x^(5/2) * (2π - 6π * ν + im * (-21/5 + 84ν/5)) +
        x^3 * (1038039/200200 - 606751ν/28600 + 400453ν^2/25740 + 25783ν^3/17160)
    )

# [Eq. (329j)](@id Blanchet2013.Eq_329j) gives the (4,1) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{4,1} &= \frac{\mathrm{i}}{84 \sqrt{10}} Δ \bigg[x^{3/2} (1 - 2 ν)
#   + x^{5/2} \left(-\frac{101}{33} + \frac{337 ν}{44} - \frac{83 ν^2}{33}\right) \\
# &+ x^3 \left(π - 2 π ν + \mathrm{i} \left(-\frac{32}{15} - 2 \ln 2
#   + ν \left(\frac{1661}{30} + 4 \ln 2\right)\right)\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329j" ℋ[4, 1] =
    im/(84√10) * Δ * @pn_expansion(
        x^(3/2) * (1 - 2ν) +
        x^(5/2) * (-101/33 + 337ν/44 - 83ν^2/33) +
        x^3 * (π - 2π * ν + im * (-32/15 - 2ln(2) + ν * (1661/30 + 4ln(2))))
    )

# [Eq. (329k)](@id Blanchet2013.Eq_329k) gives the (4,0) mode:
# ```math
# \mathcal{H}^{4,0} = -\frac{1}{504 \sqrt{2}} + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329k" ℋ[4, 0] = -1/(504√2)

# [Eq. (329l)](@id Blanchet2013.Eq_329l) gives the (5,5) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{5,5} &= \frac{625 \mathrm{i}}{96 \sqrt{66}} Δ \bigg[x^{3/2} (1 - 2 ν)
#   + x^{5/2} \left(-\frac{263}{39} + \frac{688 ν}{39} - \frac{256 ν^2}{39}\right) \\
# &+ x^3 \left(5 π - 10 π ν + \mathrm{i} \left(-\frac{181}{14}
#   + ν \left(\frac{105834}{3125} - 20 \ln(5/2)\right) + 10 \ln(5/2)\right)\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329l" ℋ[5, 5] =
    625im/(96√66) * Δ * @pn_expansion(
        x^(3/2) * (1 - 2ν) +
        x^(5/2) * (-263/39 + 688ν/39 - 256ν^2/39) +
        x^3 * (
            5π - 10π * ν +
            im * (-181/14 + ν * (105834/3125 - 20ln(5/2)) + 10ln(5/2))
        )
    )

# [Eq. (329m)](@id Blanchet2013.Eq_329m) gives the (5,4) mode:
# ```math
# \mathcal{H}^{5,4} = -\frac{32}{9 \sqrt{165}} \bigg[x^2 \left(1 - 5 ν + 5 ν^2\right)
#   + x^3 \left(-\frac{4451}{910} + \frac{3619 ν}{130} - \frac{521 ν^2}{13}
#   + \frac{339 ν^3}{26}\right)\bigg] + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329m" ℋ[5, 4] =
    -32/(9√165) * @pn_expansion(
        x^2 * (1 - 5ν + 5ν^2) +
        x^3 * (-4451/910 + 3619ν/130 - 521ν^2/13 + 339ν^3/26)
    )

# [Eq. (329n)](@id Blanchet2013.Eq_329n) gives the (5,3) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{5,3} &= -\frac{9}{32} \mathrm{i} \sqrt{\frac{3}{110}} Δ
#   \bigg[x^{3/2} (1 - 2 ν)
#   + x^{5/2} \left(-\frac{69}{13} + \frac{464 ν}{39} - \frac{88 ν^2}{39}\right) \\
# &+ x^3 \left(3 π - 6 π ν + \mathrm{i} \left(-\frac{543}{70}
#   + ν \left(\frac{83702}{3645} - 12 \ln(3/2)\right) + 6 \ln(3/2)\right)\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329n" ℋ[5, 3] =
    -9/32 * im * √(3/110) * Δ * @pn_expansion(
        x^(3/2) * (1 - 2ν) +
        x^(5/2) * (-69/13 + 464ν/39 - 88ν^2/39) +
        x^3 * (3π - 6π * ν + im * (-543/70 + ν * (83702/3645 - 12ln(3/2)) + 6ln(3/2)))
    )

# [Eq. (329o)](@id Blanchet2013.Eq_329o) gives the (5,2) mode:
# ```math
# \mathcal{H}^{5,2} = \frac{2}{27 \sqrt{55}} \bigg[x^2 \left(1 - 5 ν + 5 ν^2\right)
#   + x^3 \left(-\frac{3911}{910} + \frac{3079 ν}{130} - \frac{413 ν^2}{13}
#   + \frac{231 ν^3}{26}\right)\bigg] + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329o" ℋ[5, 2] =
    2/(27√55) * @pn_expansion(
        x^2 * (1 - 5ν + 5ν^2) +
        x^3 * (-3911/910 + 3079ν/130 - 413ν^2/13 + 231ν^3/26)
    )

# [Eq. (329p)](@id Blanchet2013.Eq_329p) gives the (5,1) mode:
# ```math
# \begin{aligned}
# \mathcal{H}^{5,1} &= \frac{\mathrm{i}}{288 \sqrt{385}} Δ \bigg[x^{3/2} (1 - 2 ν)
#   + x^{5/2} \left(-\frac{179}{39} + \frac{352 ν}{39} - \frac{4 ν^2}{39}\right) \\
# &+ x^3 \left(π - 2 π ν + \mathrm{i} \left(-\frac{181}{70} - 2 \ln 2
#   + ν \left(\frac{626}{5} + 4 \ln 2\right)\right)\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# \end{aligned}
# ```
@pn_expression eq="329p" ℋ[5, 1] =
    im/(288√385) * Δ * @pn_expansion(
        x^(3/2) * (1 - 2ν) +
        x^(5/2) * (-179/39 + 352ν/39 - 4ν^2/39) +
        x^3 * (π - 2π * ν + im * (-181/70 - 2ln(2) + ν * (626/5 + 4ln(2))))
    )

# [Eq. (329q)](@id Blanchet2013.Eq_329q) gives the (5,0) mode:
# ```math
# \mathcal{H}^{5,0} = \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329q" ℋ[5, 0] = 0

# [Eq. (329r)](@id Blanchet2013.Eq_329r) gives the (6,6) mode:
# ```math
# \mathcal{H}^{6,6} = \frac{54}{5 \sqrt{143}} \bigg[x^2 \left(1 - 5 ν + 5 ν^2\right)
#   + x^3 \left(-\frac{113}{14} + \frac{91 ν}{2} - 64 ν^2 + \frac{39 ν^3}{2}\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329r" ℋ[6, 6] =
    54/(5√143) * @pn_expansion(
        x^2 * (1 - 5ν + 5ν^2) +
        x^3 * (-113/14 + 91ν/2 - 64ν^2 + 39ν^3/2)
    )

# [Eq. (329s)](@id Blanchet2013.Eq_329s) gives the (6,5) mode:
# ```math
# \mathcal{H}^{6,5} = \frac{3125 i x^{5/2}}{504 \sqrt{429}} Δ \bigg[1 - 4 ν + 3 ν^2\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
# Here the power of ``x`` stands in the factor in front of the brackets, so the whole
# printed term is the expansion, as it is in ``\mathcal{H}^{3,0}``, ``\mathcal{H}^{6,3}``,
# and ``\mathcal{H}^{6,1}``.
@pn_expression eq="329s" ℋ[6, 5] =
    @pn_expansion(3125im * x^(5/2) / (504√429) * Δ * (1 - 4ν + 3ν^2))

# [Eq. (329t)](@id Blanchet2013.Eq_329t) gives the (6,4) mode:
# ```math
# \mathcal{H}^{6,4} = -\frac{128}{495} \sqrt{\frac{2}{39}}
#   \bigg[x^2 \left(1 - 5 ν + 5 ν^2\right)
#   + x^3 \left(-\frac{93}{14} + \frac{71 ν}{2} - 44 ν^2 + \frac{19 ν^3}{2}\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329t" ℋ[6, 4] =
    -128/495 * √(2/39) * @pn_expansion(
        x^2 * (1 - 5ν + 5ν^2) +
        x^3 * (-93/14 + 71ν/2 - 44ν^2 + 19ν^3/2)
    )

# [Eq. (329u)](@id Blanchet2013.Eq_329u) gives the (6,3) mode:
# ```math
# \mathcal{H}^{6,3} = -\frac{81 i x^{5/2}}{616 \sqrt{65}} Δ \bigg[1 - 4 ν + 3 ν^2\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329u" ℋ[6, 3] =
    @pn_expansion(-81im * x^(5/2) / (616√65) * Δ * (1 - 4ν + 3ν^2))

# [Eq. (329v)](@id Blanchet2013.Eq_329v) gives the (6,2) mode:
# ```math
# \mathcal{H}^{6,2} = \frac{2}{297 \sqrt{65}} \bigg[x^2 \left(1 - 5 ν + 5 ν^2\right)
#   + x^3 \left(-\frac{81}{14} + \frac{59 ν}{2} - 32 ν^2 + \frac{7 ν^3}{2}\right)\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329v" ℋ[6, 2] =
    2/(297√65) * @pn_expansion(
        x^2 * (1 - 5ν + 5ν^2) +
        x^3 * (-81/14 + 59ν/2 - 32ν^2 + 7ν^3/2)
    )

# [Eq. (329w)](@id Blanchet2013.Eq_329w) gives the (6,1) mode:
# ```math
# \mathcal{H}^{6,1} = \frac{i x^{5/2}}{8316 \sqrt{26}} Δ \bigg[1 - 4 ν + 3 ν^2\bigg]
#   + \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329w" ℋ[6, 1] =
    @pn_expansion(im * x^(5/2) / (8316√26) * Δ * (1 - 4ν + 3ν^2))

# [Eq. (329x)](@id Blanchet2013.Eq_329x) gives the (6,0) mode:
# ```math
# \mathcal{H}^{6,0} = \mathcal{O}\left(\frac{1}{c^7}\right) .
# ```
@pn_expression eq="329x" ℋ[6, 0] = 0

# ## The other modes
#
# Below Eq. (329x), the paper notes that the modes with ``m = 0`` are zero apart from the
# nonlinear memory, which arises at Newtonian order and gives the constants
# ``\mathcal{H}^{2,0}`` and ``\mathcal{H}^{4,0}``.  The (3,0) mode of Eq. (329f), however,
# is not zero.  The paper refers to [Favata2008](@citet) for the memory in the higher modes
# with ``m = 0``.  Favata gives the memory of the modes with even ``\ell`` and ``m = 0``
# through 3PN, with corrections from 1PN on, so Eqs. (329b) and (329k) hold the memory only
# at Newtonian order, despite their printed remainders.  The package takes the modes with
# ``m = 0`` from Favata's page.
#
# The paper then notes that at 3PN every mode with ``\ell \geq 7`` is merely Newtonian, and
# [Eqs. (330a)](@id Blanchet2013.Eq_330a) and [(330b)](@id Blanchet2013.Eq_330b) give the
# leading term of any mode with ``m \neq 0``:
# ```math
# \begin{aligned}
# \mathcal{H}^{\ell, m} &= \frac{(-)^{(\ell-m+2)/2}}{2^{\ell+1} (\frac{\ell+m}{2})!
#   (\frac{\ell-m}{2})! (2\ell-1)!!}
#   \left(\frac{5(\ell+1)(\ell+2)(\ell+m)!(\ell-m)!}{\ell(\ell-1)(2\ell+1)}\right)^{1/2} \\
# &\times σ_\ell(ν) (\mathrm{i} m)^\ell x^{\ell/2-1}
#   + \mathcal{O}\left(\frac{1}{c^{\ell-2}}\right)
#   \qquad \text{(for } \ell + m \text{ even)} , \\
# \mathcal{H}^{\ell, m} &= \frac{(-)^{(\ell-m-1)/2}}{2^{\ell-1} (\frac{\ell+m-1}{2})!
#   (\frac{\ell-m-1}{2})! (2\ell+1)!!}
#   \left(\frac{5(\ell+2)(2\ell+1)(\ell+m)!(\ell-m)!}{\ell(\ell-1)(\ell+1)}\right)^{1/2} \\
# &\times σ_{\ell+1}(ν) \, \mathrm{i} (\mathrm{i} m)^\ell x^{(\ell-1)/2}
#   + \mathcal{O}\left(\frac{1}{c^{\ell-2}}\right)
#   \qquad \text{(for } \ell + m \text{ odd)} .
# \end{aligned}
# ```
# Above Eq. (328), the paper obtains the modes with ``m < 0`` from
# ```math
# \mathcal{H}^{\ell,-m} = (-)^\ell \overline{\mathcal{H}}^{\ell, m} .
# ```
# The general member of the family combines this rule, Eqs. (330), and zero for the
# remaining modes with ``m = 0``.  It serves every mode that Eqs. (328) and (329) do not
# give: those with ``m < 0`` and those with ``\ell \geq 7``.  Halves such as
# ``(\ell+m)/2`` in Eqs. (330) are integers, so they are written with `÷`.
## This generic expression provides values for all members not given explicitly above.
@pn_expression ℋ[ℓ, m] =
    if m < 0
        @pn_expansion((-1)^ℓ * conj(ℋ[ℓ, -m]))
    elseif m == 0
        0
    elseif iseven(ℓ + m)
        (-1)^((ℓ - m + 2) ÷ 2) / (
            2^(ℓ + 1) * factorial((ℓ + m) ÷ 2) * factorial((ℓ - m) ÷ 2) *
            doublefactorial(2ℓ - 1)
        ) *
        (
            5(ℓ + 1) * (ℓ + 2) * factorial(ℓ + m) * factorial(ℓ - m) /
            (ℓ * (ℓ - 1) * (2ℓ + 1))
        )^(1/2) *
        @pn_expansion(σ[ℓ] * (im * m)^ℓ * x^(ℓ/2 - 1))
    else
        (-1)^((ℓ - m - 1) ÷ 2) / (
            2^(ℓ - 1) * factorial((ℓ + m - 1) ÷ 2) * factorial((ℓ - m - 1) ÷ 2) *
            doublefactorial(2ℓ + 1)
        ) *
        (
            5(ℓ + 2) * (2ℓ + 1) * factorial(ℓ + m) * factorial(ℓ - m) /
            (ℓ * (ℓ - 1) * (ℓ + 1))
        )^(1/2) *
        @pn_expansion(σ[ℓ + 1] * im * (im * m)^ℓ * x^((ℓ - 1)/2))
    end

#-
end # module Blanchet2013

@testitem "Blanchet (2013) upholds the contract of a reference module" setup = [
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
    # eccentric binary is outside.  The modes are evaluated through `ℓ = 8`, and again at
    # `ℓ = 20`, where `(im * m)^ℓ` overflows a machine integer and is evaluated as an exact
    # recipe.
    using PostNewtonian: check_reference, Blanchet2013
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, with_star, two_stars
    using .ReferenceSamples: eccentric, harmonic, adm

    @test isempty(
        check_reference(
            Blanchet2013,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            with_star => harmonic,
            two_stars => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
    @test isempty(
        check_reference(
            Blanchet2013,
            precessing => harmonic;
            outside=(eccentric => harmonic,),
            ℓₘᵢₙ=20,
            ℓₘₐₓ=20,
        ),
    )
end
