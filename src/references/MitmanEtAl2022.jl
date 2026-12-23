# # Mitman et al. (2022)
#
# [MitmanEtAl2022](@Citet) fix the Bondi–Metzner–Sachs (BMS) frame of numerical waveforms
# with the charges of the BMS group.  To map a waveform to the frame of post-Newtonian
# waveforms, they compute the Moreschi supermomentum of a binary on a quasicircular orbit,
# through 3PN without spins and 2PN with them.  This page transcribes the modes of that
# supermomentum, Eq. (46) and the equations of Appendix A of arXiv:2208.04356v2, with two
# corrections to Eq. (46).

@formulas module MitmanEtAl2022

# ## Notation
#
# Section I B sets ``c = G = 1``, so neither appears below.  The text below Eq. (43) defines
# ``M \equiv m_1 + m_2`` and ``ν \equiv m_1 m_2 / M^2``, and the text below Eq. (49) defines
# ``δ \equiv (M_1 - M_2)/M``, writing ``M_1`` and ``M_2`` for the same masses.
import PostNewtonian: M, ν, δ

# The text below Eq. (43) also defines ``x \equiv (M ω)^{2/3}``, where ``ω`` is the orbital
# frequency, and takes ``ψ`` to be the auxiliary phase variable of Eq. (321) of
# [Blanchet2013](@citet), which is the package's `Φ`.  The package's `x` is defined from
# half the frequency of the (2,2) mode, and it differs from this ``x`` only at 4PN, beyond
# the terms of this paper.
import PostNewtonian: x, Φ as ψ

# With ``M_1`` and ``M_2`` the masses and ``\vec{S}_1`` and ``\vec{S}_2`` the spins of the
# two black holes, Eqs. (48) and (49) define
# ```math
# \vec{S} \equiv \vec{S}_1 + \vec{S}_2 , \qquad
# \vec{Σ} \equiv M \left(\frac{\vec{S}_2}{M_2} - \frac{\vec{S}_1}{M_1}\right) .
# ```
# A spin has the dimension of a mass squared, as in the package.  The text below Eq. (49)
# defines the unit vector ``\hat{n}`` from black hole 2 to black hole 1, the unit vector
# ``\hat{λ}`` along ``d\hat{n}/du``, and ``\hat{\ell} = \hat{n} \times \hat{λ}``, which are
# the package's `n̂`, `λ̂`, and `ℓ̂`.  The direction of ``\hat{n}`` fixes the sign of the
# modes with odd ``m``.  The components of ``\vec{S}`` along these vectors are ``S_n``,
# ``S_λ``, and ``S_\ell``, and those of ``\vec{Σ}`` are named in the same way.  Eqs. (A1f)
# and (A1p) write ``S_l`` and ``Σ_l`` for ``S_\ell`` and ``Σ_\ell``.
import PostNewtonian: S⃗, Σ⃗, n̂, λ̂, ℓ̂
@variable Sₙ = S⃗ ⋅ n̂
@variable Sλ = S⃗ ⋅ λ̂
@variable Sₗ = S⃗ ⋅ ℓ̂
@variable Σₙ = Σ⃗ ⋅ n̂
@variable Σλ = Σ⃗ ⋅ λ̂
@variable Σₗ = Σ⃗ ⋅ ℓ̂

# Eq. (32) defines the Moreschi supermomentum ``Ψ_\text{M}``, and Eq. (39) gives it, apart
# from the Arnowitt–Deser–Misner mass ``M_\text{ADM}``, as an integral of ``|\dot{h}|^2``,
# so the sign of the strain does not enter it.  Eq. (40) gives its modes on the orthonormal
# spherical harmonics of spin weight 0.

# ## Domain
#
# The formulas hold for orbits without eccentricity, with the spins in any direction.
# Section III A calls the bodies black holes, and the terms quadratic in the spins hold only
# for black holes, but every quantity in the formulas is defined for any binary, so the
# domain names no kind of body.  For precessing spins, the in-plane parts of those terms in
# Eq. (A1b) differ from the corresponding terms of the binding energy averaged over an
# orbit, although the text below Eq. (49) says that the (0,0) mode matches the energy with
# spins.
#
# The paper names neither coordinates nor spin variables, so the domain names neither.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The series of Appendix A
#
# The modes of the supermomentum are assembled in [Eq. (46)](@ref MitmanEtAl2022.Eq_46)
# from the series of Appendix A.  This page types the series first, and Eq. (46) last, so
# that each definition stands below the quantities that it names.
#
# Each ``\mathcal{P}`` is a series relative to the factor in front of it in Eq. (46), so
# every power of ``x`` in Appendix A belongs to the series and stands inside
# `@pn_expansion`.  Where an equation prints braces, the number in front of them stays
# outside, and a power of ``x`` in front of them goes inside.
#
# [Eq. (A1a)](@id MitmanEtAl2022.Eq_A1a) gives the terms of the (0,0) mode without spins:
# ```math
# \mathcal{P}^{(0,0)} = 1 + x \left(-\frac{3}{4} - \frac{ν}{12}\right)
#   + x^2 \left(-\frac{27}{8} + \frac{19 ν}{8} - \frac{ν^2}{24}\right)
#   + x^3 \left(-\frac{675}{64} + \left(\frac{34445}{576} - \frac{205 π^2}{96}\right) ν
#   - \frac{155 ν^2}{96} - \frac{35 ν^3}{5184}\right) .
# ```
@pn_expression eq="A1a" 𝒫[0, 0] = @pn_expansion(
    1 +
    x * (-3/4 - ν/12) +
    x^2 * (-27/8 + 19ν/8 - ν^2/24) +
    x^3 * (-675/64 + (34445/576 - 205π^2/96)ν - 155ν^2/96 - 35ν^3/5184)
)

# [Eq. (A1b)](@id MitmanEtAl2022.Eq_A1b) gives its terms with spins:
# ```math
# \begin{aligned}
# \mathcal{P}_\text{spin}^{(0,0)} &= x^{3/2} \left(\frac{14 S_\ell}{3 M^2}
#   + \frac{2 δ Σ_\ell}{M^2}\right) \\
# &\phantom{=.} + x^2 \left(-\frac{16 \vec{S} \cdot \vec{S} + 3 \vec{Σ} \cdot \vec{Σ}
#   + 32 S_\ell^2 + 9 Σ_\ell^2}{12 M^4}
#   - \frac{4 δ \left(\vec{S} \cdot \vec{Σ} + 2 S_\ell Σ_\ell\right)}{3 M^4}
#   + \frac{4 \left(\vec{Σ} \cdot \vec{Σ} + 2 Σ_\ell^2\right) ν}{3 M^4}\right) .
# \end{aligned}
# ```
@pn_expression eq="A1b" 𝒫ₛₚᵢₙ[0, 0] = @pn_expansion(
    x^(3/2) * (14Sₗ / (3M^2) + 2δ * Σₗ / M^2) +
    x^2 * (
        -(16S⃗ ⋅ S⃗ + 3Σ⃗ ⋅ Σ⃗ + 32Sₗ^2 + 9Σₗ^2) / (12M^4) -
        4δ * (S⃗ ⋅ Σ⃗ + 2Sₗ * Σₗ) / (3M^4) +
        4(Σ⃗ ⋅ Σ⃗ + 2Σₗ^2) * ν / (3M^4)
    )
)

# [Eq. (A1c)](@id MitmanEtAl2022.Eq_A1c) gives the terms of the (1,1) mode without spins:
# ```math
# \mathcal{P}^{(1,1)} = \frac{43}{70} \sqrt{\frac{3}{2}} \Bigg\lbrace
#   x^3 \left(\frac{1856 δ ν}{129}\right) \Bigg\rbrace .
# ```
@pn_expression eq="A1c" 𝒫[1, 1] = 43/70 * √(3/2) * @pn_expansion(x^3 * (1856δ * ν / 129))

# [Eq. (A1d)](@id MitmanEtAl2022.Eq_A1d) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(1,1)} = 0 .
# ```
@pn_expression eq="A1d" 𝒫ₛₚᵢₙ[1, 1] = 0

# [Eq. (A1e)](@id MitmanEtAl2022.Eq_A1e) gives the terms of the (2,1) mode without spins:
# ```math
# \mathcal{P}^{(2,1)} = 0 .
# ```
@pn_expression eq="A1e" 𝒫[2, 1] = 0

# [Eq. (A1f)](@id MitmanEtAl2022.Eq_A1f) gives its terms with spins:
# ```math
# \begin{aligned}
# \mathcal{P}_\text{spin}^{(2,1)} &= \frac{61}{14 \sqrt{30}} \Bigg\lbrace
#   x^{3/2} \left(-\frac{\left(S_n - i S_λ\right)}{M^2}
#   - \frac{375 δ \left(Σ_n - i Σ_λ\right)}{488 M^2}\right) \\
# &\phantom{=.\frac{61}{14\sqrt{30}}\Bigg\lbrace} + x^2 \Bigg(
#   \frac{10 \left(3 S_l \left(S_n - i S_λ\right)
#   + Σ_l \left(Σ_n - i Σ_λ\right)\right)}{61 M^4}
#   + \frac{15 δ \left(\left(S_n - i S_λ\right) Σ_l
#   + S_l \left(Σ_n - i Σ_λ\right)\right)}{61 M^4} \\
# &\phantom{=.\frac{61}{14\sqrt{30}}\Bigg\lbrace+x^{2}\Bigg(}
#   - \frac{30 ν Σ_l \left(Σ_n - i Σ_λ\right)}{61 M^4}\Bigg) \Bigg\rbrace .
# \end{aligned}
# ```
@pn_expression eq="A1f" 𝒫ₛₚᵢₙ[2, 1] =
    61/(14√30) * @pn_expansion(
        x^(3/2) * (-(Sₙ - im * Sλ) / M^2 - 375δ * (Σₙ - im * Σλ) / (488M^2)) +
        x^2 * (
            10(3Sₗ * (Sₙ - im * Sλ) + Σₗ * (Σₙ - im * Σλ)) / (61M^4) +
            15δ * ((Sₙ - im * Sλ) * Σₗ + Sₗ * (Σₙ - im * Σλ)) / (61M^4) -
            30ν * Σₗ * (Σₙ - im * Σλ) / (61M^4)
        )
    )

# [Eq. (A1g)](@id MitmanEtAl2022.Eq_A1g) gives the terms of the (2,0) mode without spins:
# ```math
# \begin{aligned}
# \mathcal{P}^{(2,0)} &= \frac{2}{7} \sqrt{5} \Bigg\lbrace 1
#   + x \left(-\frac{4075}{4032} + \frac{67 ν}{48}\right)
#   + x^2 \left(-\frac{151877213}{67060224} - \frac{123815 ν}{44352}
#   + \frac{205 ν^2}{352}\right)
#   + π x^{5/2} \left(-\frac{253}{336} + \frac{253 ν}{84}\right) \\
# &\phantom{=.\frac{2}{7}\sqrt{5}\Bigg\lbrace}
#   + x^3 \left(-\frac{4397711103307}{532580106240}
#   + \left(\frac{700464542023}{13948526592} - \frac{205 π^2}{96}\right) ν
#   + \frac{69527951 ν^2}{166053888} + \frac{1321981 ν^3}{5930496}\right) \Bigg\rbrace .
# \end{aligned}
# ```
@pn_expression eq="A1g" 𝒫[2, 0] =
    2/7 * √5 * @pn_expansion(
        1 +
        x * (-4075/4032 + 67ν/48) +
        x^2 * (-151877213/67060224 - 123815ν/44352 + 205ν^2/352) +
        π * x^(5/2) * (-253/336 + 253ν/84) +
        x^3 * (
            -4397711103307/532580106240 +
            (700464542023/13948526592 - 205π^2/96)ν +
            69527951ν^2/166053888 +
            1321981ν^3/5930496
        )
    )

# [Eq. (A1h)](@id MitmanEtAl2022.Eq_A1h) gives its terms with spins:
# ```math
# \begin{aligned}
# \mathcal{P}_\text{spin}^{(2,0)} &= \frac{2}{7} \sqrt{5} \Bigg\lbrace
#   x^{3/2} \left(\frac{16 S_\ell}{3 M^2} + \frac{419 δ Σ_\ell}{160 M^2}\right) \\
# &\phantom{=.\frac{2}{7}\sqrt{5}\Bigg\lbrace}
#   + x^2 \left(-\frac{128 \vec{S} \cdot \vec{S} + 24 \vec{Σ} \cdot \vec{Σ}
#   + 256 S_\ell^2 + 75 Σ_\ell^2}{96 M^4}
#   - \frac{4 δ \left(\vec{S} \cdot \vec{Σ} + 2 S_\ell Σ_\ell\right)}{3 M^4}
#   + \frac{4 \left(\vec{Σ} \cdot \vec{Σ} + 2 Σ_\ell^2\right) ν}{3 M^4}\right)
#   \Bigg\rbrace .
# \end{aligned}
# ```
@pn_expression eq="A1h" 𝒫ₛₚᵢₙ[2, 0] =
    2/7 * √5 * @pn_expansion(
        x^(3/2) * (16Sₗ / (3M^2) + 419δ * Σₗ / (160M^2)) +
        x^2 * (
            -(128S⃗ ⋅ S⃗ + 24Σ⃗ ⋅ Σ⃗ + 256Sₗ^2 + 75Σₗ^2) / (96M^4) -
            4δ * (S⃗ ⋅ Σ⃗ + 2Sₗ * Σₗ) / (3M^4) +
            4(Σ⃗ ⋅ Σ⃗ + 2Σₗ^2) * ν / (3M^4)
        )
    )

# [Eq. (A1i)](@id MitmanEtAl2022.Eq_A1i) gives the terms of the (3,3) mode without spins:
# ```math
# \mathcal{P}^{(3,3)} = -\frac{44 x^3 δ ν}{27 \sqrt{35}} .
# ```
@pn_expression eq="A1i" 𝒫[3, 3] = @pn_expansion(-44x^3 * δ * ν / (27√35))

# [Eq. (A1j)](@id MitmanEtAl2022.Eq_A1j) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(3,3)} = 0 .
# ```
@pn_expression eq="A1j" 𝒫ₛₚᵢₙ[3, 3] = 0

# [Eq. (A1k)](@id MitmanEtAl2022.Eq_A1k) gives the terms of the (3,1) mode without spins:
# ```math
# \mathcal{P}^{(3,1)} = \frac{223}{120 \sqrt{21}} \Bigg\lbrace
#   x^3 \left(\frac{3872 δ ν}{223}\right) \Bigg\rbrace .
# ```
@pn_expression eq="A1k" 𝒫[3, 1] = 223/(120√21) * @pn_expansion(x^3 * (3872δ * ν / 223))

# [Eq. (A1l)](@id MitmanEtAl2022.Eq_A1l) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(3,1)} = 0 .
# ```
@pn_expression eq="A1l" 𝒫ₛₚᵢₙ[3, 1] = 0

# [Eq. (A1m)](@id MitmanEtAl2022.Eq_A1m) gives the terms of the (4,4) mode without spins:
# ```math
# \mathcal{P}^{(4,4)} = -\frac{4}{3} i \sqrt{\frac{2}{35}} x^{5/2} ν .
# ```
@pn_expression eq="A1m" 𝒫[4, 4] = @pn_expansion(-4/3 * im * √(2/35) * x^(5/2) * ν)

# [Eq. (A1n)](@id MitmanEtAl2022.Eq_A1n) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(4,4)} = 0 .
# ```
@pn_expression eq="A1n" 𝒫ₛₚᵢₙ[4, 4] = 0

# [Eq. (A1o)](@id MitmanEtAl2022.Eq_A1o) gives the terms of the (4,1) mode without spins:
# ```math
# \mathcal{P}^{(4,1)} = 0 .
# ```
@pn_expression eq="A1o" 𝒫[4, 1] = 0

# [Eq. (A1p)](@id MitmanEtAl2022.Eq_A1p) gives its terms with spins:
# ```math
# \begin{aligned}
# \mathcal{P}_\text{spin}^{(4,1)} &= \frac{13}{56 \sqrt{5}} \Bigg\lbrace
#   x^{3/2} \left(-\frac{\left(S_n - i S_λ\right)}{M^2}
#   - \frac{34 δ \left(Σ_n - i Σ_λ\right)}{39 M^2}\right) \\
# &\phantom{=.\frac{13}{56\sqrt{5}}\Bigg\lbrace} + x^2 \Bigg(
#   \frac{10 \left(3 S_l \left(S_n - i S_λ\right)
#   + Σ_l \left(Σ_n - i Σ_λ\right)\right)}{117 M^4}
#   + \frac{5 δ \left(\left(S_n - i S_λ\right) Σ_l
#   + S_l \left(Σ_n - i Σ_λ\right)\right)}{39 M^4} \\
# &\phantom{=.\frac{13}{56\sqrt{5}}\Bigg\lbrace+x^{2}\Bigg(}
#   - \frac{10 ν Σ_l \left(Σ_n - i Σ_λ\right)}{39 M^4}\Bigg) \Bigg\rbrace .
# \end{aligned}
# ```
@pn_expression eq="A1p" 𝒫ₛₚᵢₙ[4, 1] =
    13/(56√5) * @pn_expansion(
        x^(3/2) * (-(Sₙ - im * Sλ) / M^2 - 34δ * (Σₙ - im * Σλ) / (39M^2)) +
        x^2 * (
            10(3Sₗ * (Sₙ - im * Sλ) + Σₗ * (Σₙ - im * Σλ)) / (117M^4) +
            5δ * ((Sₙ - im * Sλ) * Σₗ + Sₗ * (Σₙ - im * Σλ)) / (39M^4) -
            10ν * Σₗ * (Σₙ - im * Σλ) / (39M^4)
        )
    )

# [Eq. (A1q)](@id MitmanEtAl2022.Eq_A1q) gives the terms of the (4,0) mode without spins:
# ```math
# \begin{aligned}
# \mathcal{P}^{(4,0)} &= \frac{1}{42} \Bigg\lbrace 1
#   + x \left(-\frac{180101}{29568} + \frac{27227 ν}{1056}\right) \\
# &\phantom{=.\frac{1}{42}\Bigg\lbrace}
#   + x^2 \left(\frac{2201411267}{158505984} - \frac{34829479 ν}{432432}
#   + \frac{844951 ν^2}{27456}\right)
#   + x^{5/2} \left(-\frac{13565 π}{1232} + \frac{13565 π ν}{308}\right) \\
# &\phantom{=.\frac{1}{42}\Bigg\lbrace}
#   + x^3 \left(\frac{15240463356751}{781117489152}
#   + \left(-\frac{1029744557245}{27897053184} - \frac{205 π^2}{96}\right) ν
#   - \frac{4174614175 ν^2}{36900864} + \frac{221405645 ν^3}{11860992}\right)
#   \Bigg\rbrace .
# \end{aligned}
# ```
@pn_expression eq="A1q" 𝒫[4, 0] =
    1/42 * @pn_expansion(
        1 +
        x * (-180101/29568 + 27227ν/1056) +
        x^2 * (2201411267/158505984 - 34829479ν/432432 + 844951ν^2/27456) +
        x^(5/2) * (-13565π/1232 + 13565π * ν / 308) +
        x^3 * (
            15240463356751/781117489152 +
            (-1029744557245/27897053184 - 205π^2/96)ν -
            4174614175ν^2/36900864 +
            221405645ν^3/11860992
        )
    )

# [Eq. (A1r)](@id MitmanEtAl2022.Eq_A1r) gives its terms with spins:
# ```math
# \begin{aligned}
# \mathcal{P}_\text{spin}^{(4,0)} &= \frac{1}{42} \Bigg\lbrace
#   x^{3/2} \left(\frac{10 S_\ell}{M^2} + \frac{57 δ Σ_\ell}{8 M^2}\right) \\
# &\phantom{=.\frac{1}{42}\Bigg\lbrace}
#   + x^2 \left(-\frac{64 \vec{S} \cdot \vec{S} + 12 \vec{Σ} \cdot \vec{Σ}
#   + 128 S_\ell^2 + 41 Σ_\ell^2}{48 M^4}
#   - \frac{4 δ \left(\vec{S} \cdot \vec{Σ} + 2 S_\ell Σ_\ell\right)}{3 M^4}
#   + \frac{4 \left(\vec{Σ} \cdot \vec{Σ} + 2 Σ_\ell^2\right) ν}{3 M^4}\right)
#   \Bigg\rbrace .
# \end{aligned}
# ```
@pn_expression eq="A1r" 𝒫ₛₚᵢₙ[4, 0] =
    1/42 * @pn_expansion(
        x^(3/2) * (10Sₗ / M^2 + 57δ * Σₗ / (8M^2)) +
        x^2 * (
            -(64S⃗ ⋅ S⃗ + 12Σ⃗ ⋅ Σ⃗ + 128Sₗ^2 + 41Σₗ^2) / (48M^4) -
            4δ * (S⃗ ⋅ Σ⃗ + 2Sₗ * Σₗ) / (3M^4) +
            4(Σ⃗ ⋅ Σ⃗ + 2Σₗ^2) * ν / (3M^4)
        )
    )

# [Eq. (A1s)](@id MitmanEtAl2022.Eq_A1s) gives the terms of the (5,5) mode without spins:
# ```math
# \mathcal{P}^{(5,5)} = -\frac{36 x^3 δ ν}{5 \sqrt{77}} .
# ```
@pn_expression eq="A1s" 𝒫[5, 5] = @pn_expansion(-36x^3 * δ * ν / (5√77))

# [Eq. (A1t)](@id MitmanEtAl2022.Eq_A1t) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(5,5)} = 0 .
# ```
@pn_expression eq="A1t" 𝒫ₛₚᵢₙ[5, 5] = 0

# [Eq. (A1u)](@id MitmanEtAl2022.Eq_A1u) gives the terms of the (5,3) mode without spins:
# ```math
# \mathcal{P}^{(5,3)} = \frac{4 x^3 δ ν}{27 \sqrt{385}} .
# ```
@pn_expression eq="A1u" 𝒫[5, 3] = @pn_expansion(4x^3 * δ * ν / (27√385))

# [Eq. (A1v)](@id MitmanEtAl2022.Eq_A1v) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(5,3)} = 0 .
# ```
@pn_expression eq="A1v" 𝒫ₛₚᵢₙ[5, 3] = 0

# [Eq. (A1w)](@id MitmanEtAl2022.Eq_A1w) gives the terms of the (5,1) mode without spins:
# ```math
# \mathcal{P}^{(5,1)} = \frac{2}{21} \sqrt{\frac{2}{165}} \Bigg\lbrace
#   x^3 \left(26 δ ν\right) \Bigg\rbrace .
# ```
@pn_expression eq="A1w" 𝒫[5, 1] = 2/21 * √(2/165) * @pn_expansion(x^3 * (26δ * ν))

# [Eq. (A1x)](@id MitmanEtAl2022.Eq_A1x) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(5,1)} = 0 .
# ```
@pn_expression eq="A1x" 𝒫ₛₚᵢₙ[5, 1] = 0

# [Eq. (A1y)](@id MitmanEtAl2022.Eq_A1y) gives the terms of the (6,0) mode without spins:
# ```math
# \begin{aligned}
# \mathcal{P}^{(6,0)} &= -\frac{4195}{177408 \sqrt{13}} x \Bigg\lbrace 1
#   - \frac{3612 ν}{839}
#   + x \left(-\frac{45661561}{6342840} + \frac{101414 ν}{2517}
#   - \frac{48118 ν^2}{839}\right)
#   + x^{3/2} \left(\frac{1248 π}{839} - \frac{4992 π ν}{839}\right) \\
# &\phantom{=.-\frac{4195}{177408\sqrt{13}}x\Bigg\lbrace}
#   + x^2 \left(\frac{3012132889099}{144921208320} - \frac{27653500031 ν}{191694720}
#   + \frac{1317967427 ν^2}{4107744} - \frac{24793657 ν^3}{342312}\right) \Bigg\rbrace .
# \end{aligned}
# ```
# The ``x`` in front of the braces goes inside the expansion, so that the series starts at
# 1PN.
@pn_expression eq="A1y" 𝒫[6, 0] =
    -4195/(177408√13) * @pn_expansion(
        x * (
            1 - 3612ν/839 +
            x * (-45661561/6342840 + 101414ν/2517 - 48118ν^2/839) +
            x^(3/2) * (1248π/839 - 4992π * ν / 839) +
            x^2 * (
                3012132889099/144921208320 - 27653500031ν/191694720 +
                1317967427ν^2/4107744 - 24793657ν^3/342312
            )
        )
    )

# [Eq. (A1z)](@id MitmanEtAl2022.Eq_A1z) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(6,0)} = 0 .
# ```
@pn_expression eq="A1z" 𝒫ₛₚᵢₙ[6, 0] = 0

# [Eq. (A1aa)](@id MitmanEtAl2022.Eq_A1aa) gives the terms of the (8,0) mode without spins:
# ```math
# \begin{aligned}
# \mathcal{P}^{(8,0)} &= \frac{75601}{8895744 \sqrt{17}} x^2 \Bigg\lbrace 1
#   - \frac{452070 ν}{75601} + \frac{733320 ν^2}{75601} \\
# &\phantom{=.\frac{75601}{8895744\sqrt{17}}x^2}
#   + x \left(-\frac{265361599}{33869248} + \frac{18177898147 ν}{321757856}
#   - \frac{722521125 ν^2}{5745676} + \frac{261283995 ν^3}{2872838}\right) \Bigg\rbrace .
# \end{aligned}
# ```
# The ``x^2`` in front of the braces goes inside the expansion, so that the series starts
# at 2PN.
@pn_expression eq="A1aa" 𝒫[8, 0] =
    75601/(8895744√17) * @pn_expansion(
        x^2 * (
            1 - 452070ν/75601 + 733320ν^2/75601 +
            x * (
                -265361599/33869248 + 18177898147ν/321757856 -
                722521125ν^2/5745676 + 261283995ν^3/2872838
            )
        )
    )

# [Eq. (A1bb)](@id MitmanEtAl2022.Eq_A1bb) gives its terms with spins:
# ```math
# \mathcal{P}_\text{spin}^{(8,0)} = 0 .
# ```
@pn_expression eq="A1bb" 𝒫ₛₚᵢₙ[8, 0] = 0

# ## The other modes
#
# Appendix A calls its list of modes complete.  By Eq. (B7), however, the (10,0) memory
# mode of [Favata2008](@citet), [Eq. (4.3e)](@ref Favata2008.Eq_4_3e), implies a nonzero
# ``\mathcal{P}^{(10,0)}`` at 3PN.  The list omits it, so the general member below gives
# zero for it.
#
# Appendix A gives only the modes with ``m ≥ 0``.  The supermomentum is real, because
# Eq. (34) gives it as ``\mathcal{E} - M_\text{ADM}``, where Eq. (30) defines
# ``\mathcal{E}`` as an integral of ``|\dot{σ}|^2``.  Eq. (42) with ``s = 0`` gives
# ``\overline{{}_0Y_{\ell,m}} = (-1)^m \, {}_0Y_{\ell,-m}``, so the modes of the
# supermomentum obey
# ``Ψ_\text{M}^{(\ell,-m)} = (-1)^m \, \overline{Ψ_\text{M}^{(\ell,m)}}``.  By Eq. (46),
# the terms without spins, which are the whole of ``\mathcal{P}`` for a binary without
# spins, then obey
# ```math
# \mathcal{P}^{(\ell,-m)} = (-1)^m \, \overline{\mathcal{P}^{(\ell,m)}} .
# ```
# Every other mode is zero, because Appendix A lists no other.
## This generic expression provides values for all members not given explicitly above.
@pn_expression 𝒫[ℓ, m] = m < 0 ? @pn_expansion((-1)^m * conj(𝒫[ℓ, -m])) : 0

# The terms with spins are the difference of two series that obey this rule, so they obey
# it too:
# ```math
# \mathcal{P}_\text{spin}^{(\ell,-m)}
#   = (-1)^m \, \overline{\mathcal{P}_\text{spin}^{(\ell,m)}} .
# ```
## This generic expression provides values for all members not given explicitly above.
@pn_expression 𝒫ₛₚᵢₙ[ℓ, m] = m < 0 ? @pn_expansion((-1)^m * conj(𝒫ₛₚᵢₙ[ℓ, -m])) : 0

# ## The supermomentum
#
# Appendix A gives each series ``\mathcal{P}^{(\ell,m)}`` in two parts: the terms without
# spins, which it also writes ``\mathcal{P}^{(\ell,m)}``, and the terms with spins,
# ``\mathcal{P}_\text{spin}^{(\ell,m)}``.  The ``\mathcal{P}^{(\ell,m)}`` of Eq. (46) is
# their sum, since the text below Eq. (49) says that the (0,0) mode matches the binding
# energy with spins, which only the sum can do.  [Eq. (46)](@id MitmanEtAl2022.Eq_46) gives
# each mode of the supermomentum in terms of that sum, whose two parts the sections above
# transcribe:
# ```math
# Ψ_\text{M}^{(\ell,m)} = \frac{2 M ν x}{R^{2}} \sqrt{\frac{π}{4}} \mathcal{P}^{(\ell,m)}
#   e^{-i m ψ} - M δ_{\ell,0} δ_{m,0} .
# ```
# Unlike the pages of the strain, which give only the amplitudes, this page types Eq. (46)
# whole, with its phase.  The package needs the modes in the co-orbital frame, which do not
# have the phase, so the page first defines the amplitude
# ```math
# \mathcal{A}^{(\ell,m)} = 2 M ν x \sqrt{\frac{π}{4}} \mathcal{P}^{(\ell,m)}
#   - \sqrt{4π} M δ_{\ell,0} δ_{m,0} ,
# ```
# with the two corrections that the code marks.  As printed, the first term of Eq. (46) has
# a factor ``1/R^2``, where ``R`` is the distance from the source.  The supermomentum has
# the dimension of a mass, as the last term shows, and Eq. (B7) follows from Eqs. (B6) and
# (46) only without that factor, so the code omits it.
#
# The last term is the (0,0) mode of the constant ``-M_\text{ADM}`` of Eq. (34), as the text
# below Eq. (46) says.  On the orthonormal harmonics of Eq. (40), that mode is
# ``-\sqrt{4π} M``, not ``-M``, so the code has the factor ``\sqrt{4π}``.  The (0,0) mode is
# then ``-\sqrt{4π}`` times the Bondi mass ``M + E``, since its first term is
# ``-\sqrt{4π}`` times the binding energy ``E``.  The Kronecker deltas are written as
# comparisons, because the symbol ``δ`` is taken by ``(M_1 - M_2)/M``.
@pn_expression 𝒜[ℓ, m] =
    2M * ν * x * √(π/4) *  # corrected: no factor 1/R²
    @pn_expansion(𝒫[ℓ, m] + 𝒫ₛₚᵢₙ[ℓ, m]) -
    √(4π) * M * (ℓ == 0) * (m == 0)  # corrected: √(4π) M, not M

# Eq. (46) is then the amplitude times the phase.  The constant has ``m = 0``, so its phase
# is 1, and the product is Eq. (46) with its corrections:
# ```math
# Ψ_\text{M}^{(\ell,m)} = \mathcal{A}^{(\ell,m)} e^{-i m ψ} .
# ```
@pn_expression Ψ_M[ℓ, m] = 𝒜[ℓ, m] * exp(-im * m * ψ)

#-
end # module MitmanEtAl2022

@testitem "Mitman et al. (2022) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits orbits without eccentricity, with spins in any direction, and
    # doesn't require a particular convention, so precessing binaries and a sample in ADM
    # coordinates are inside, and an eccentric binary is outside.  The in-plane parts of the
    # terms quadratic in the spins are in doubt (see the Domain section above), and those
    # terms hold only for black holes, but the domain doesn't require black holes yet, so it
    # admits a neutron star.  The paper gives modes from `ℓ = 0`, so the modes are evaluated
    # from `ℓ = 0` through `ℓ = 8`.
    using PostNewtonian: check_reference, MitmanEtAl2022
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            MitmanEtAl2022,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
            ℓₘᵢₙ=0,
        ),
    )
end
