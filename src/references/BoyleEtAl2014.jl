# # Boyle et al. (2014)
#
# [BoyleEtAl2014](@Citet) show that the modes of a precessing binary are not symmetric
# between ``m`` and ``-m`` in any frame, and trace the asymmetry to the terms of the modes
# that depend on the spins.  Their Appendix A gives those terms through 2PN, for spins in
# any direction.  This page transcribes them, Eqs. (A5) of arXiv:1409.4431v2, with a
# correction to the terms quadratic in the spins.

@formulas module BoyleEtAl2014

# ## Notation
#
# The text below Eqs. (A1) sets ``G = c = 1``, so neither appears below.  Eqs. (A1a)–(A1c)
# define the total mass ``M \coloneqq M_1 + M_2`` and the ratios
# ``ν \coloneqq M_1 M_2 / M^2`` and ``δ \coloneqq (M_1 - M_2)/M``, as the package does.
import PostNewtonian: M, ν, δ

# With ``\vec{S}_1`` and ``\vec{S}_2`` the spins of the two black holes, Eqs. (A1d) and
# (A1e) define
# ```math
# \vec{S} \coloneqq \vec{S}_1 + \vec{S}_2 , \qquad
# \vec{Σ} \coloneqq M \left(\frac{\vec{S}_2}{M_2} - \frac{\vec{S}_1}{M_1}\right) ,
# ```
# as in the package.  Below Eq. (5) the paper writes
# ``\vec{Σ}/M = M_2 \vec{χ}_2 - M_1 \vec{χ}_1``, so each spin is
# ``\vec{S}_A = M_A^2 \vec{χ}_A``, as the package's is.  The text above Eq. (A2) says that
# the modes come from the metric perturbations of Eqs. (4.9) of [Kidder1995](@citet) and
# Eqs. (4.13) and (4.15) of [BuonannoEtAl2012](@citet).  The latter are written in the
# spins of constant magnitude defined by Eqs. (3.7) of that paper, under the covariant
# supplementary condition, and Section IV A of that paper notes that this choice changes
# the spin terms at 2PN.  The spins ``\vec{S}_1`` and ``\vec{S}_2`` of this page are
# therefore those spins.  Earlier versions of the package also cited Eq. (F15b) of
# [WillWiseman1996](@citet), which gives the spin–orbit term at 1.5PN as a tensor.
#
# Below Eqs. (A1), ``\hat{n}`` is the unit vector from body 2 to body 1, ``\hat{λ}`` is the
# unit vector along ``d\hat{n}/dt``, and ``\hat{\ell} = \hat{n} \times \hat{λ}``.  A
# subscript ``n``, ``λ``, or ``\ell`` is the component along one of them, as in ``S_n =
# \vec{S} \cdot \hat{n}`` and ``S_{1λ} = \vec{S}_1 \cdot \hat{λ}``.  This module imports
# those of ``\vec{S}`` and ``\vec{Σ}`` from the page of [BoheEtAl2012](@citet), whose spins
# are ``c`` times the angular momenta of the bodies, which is the same where ``c = 1``.
import ..BoheEtAl2012: Sₙ, Sλ, Sₗ, Σₙ, Σλ, Σₗ

# The terms quadratic in the spins are corrected below with the effective spins
# ``\vec{S}_0^+`` and ``\vec{S}_0^-``, which this paper does not use.  Eq. (3.4) of
# [BuonannoEtAl2012](@citet) defines ``\vec{S}_0^+``, and ``\vec{S}_0^-`` is obtained from
# it by exchanging the labels of the bodies, as the sentence below that equation says.  Both
# depend on the constants ``κ_1`` and ``κ_2`` of the quadrupoles induced by the spins, and
# for two black holes both equal ``M (\vec{S}_1/M_1 + \vec{S}_2/M_2)``.  The module
# imports them from the page of that paper, where they are computed in real numbers, so a
# binary with ``κ_1 κ_2 > 1`` raises a `DomainError` there.
import ..BuonannoEtAl2012: S⃗₀⁺, S⃗₀⁻
import PostNewtonian: n̂, λ̂, ℓ̂

# Their components are written with the subscripts above.
@variable S₀⁺ₙ = S⃗₀⁺ ⋅ n̂
@variable S₀⁺λ = S⃗₀⁺ ⋅ λ̂
@variable S₀⁺ₗ = S⃗₀⁺ ⋅ ℓ̂
@variable S₀⁻ₙ = S⃗₀⁻ ⋅ n̂
@variable S₀⁻λ = S⃗₀⁻ ⋅ λ̂
@variable S₀⁻ₗ = S⃗₀⁻ ⋅ ℓ̂

# Eq. (A1f) defines the expansion parameter from the orbital angular velocity
# ``\vec{Ω}_\text{orb} = \hat{n} \times \dot{\hat{n}}`` of Eq. (16), as
# ``v \coloneqq (M |\vec{Ω}_\text{orb}|)^{1/3} = \sqrt{x}``.  The package defines `v` from
# half the frequency of the (2,2) mode, which differs from the paper's ``v`` at 4PN.  The
# package's frame turns with the phase of that mode, so its ``x`` axis differs from
# ``\hat{n}`` by an angle of 1.5PN size.  Each difference changes these terms, the first of
# which is at 1PN, only beyond 2PN.
import PostNewtonian: v

# Eq. (A2) defines the strain from the metric perturbation ``h_{jk}``,
# ```math
# h \coloneqq \frac{1}{2} \left[\left(\varphi^j \varphi^k - \vartheta^j \vartheta^k\right)
#   + i \left(\vartheta^j \varphi^k + \varphi^j \vartheta^k\right)\right] h_{jk} ,
# ```
# where ``\vartheta`` and ``\varphi`` are the spherical coordinates of the frame
# ``(\hat{x}, \hat{y}, \hat{z}) = (\hat{n}, \hat{λ}, \hat{\ell})``.  The paper writes this
# as ``h = h_+ - i h_\times``, so ``h_+ = (h_{\varphi\varphi} - h_{\vartheta\vartheta})/2``
# and ``h_\times = -h_{\vartheta\varphi}``.  These are the negatives of the package's
# ``h_+`` and ``h_\times``, so this ``h`` is the negative of the package's strain; the paper
# chose its sign to agree with the modes of [Blanchet2013](@citet).  The modes
# ``h^{\ell,m}`` of Eq. (A3) are the components of ``h`` on the harmonics
# ``{}_{-2}Y_{\ell,m}`` of Eq. (1), and Eq. (A4) rescales them by the leading term of
# ``h^{2,2}``, so that ``\hat{h}^{2,2} = 1`` at leading order:
# ```math
# \hat{h} \coloneqq \frac{1}{8 ν v^2} \sqrt{\frac{5}{π}} \frac{R}{M} h ,
# ```
# where ``R`` is the distance from the source to the sphere of observation, as Section IV
# says below Eq. (25), and not the package's rotor `R`.  The package applies this
# normalization and the sign once, where it assembles its modes, so the page defines no
# ``h``.  Eqs. (A5) give the part of ``\hat{h}^{\ell,m}`` that depends on the spins,
# written ``\hat{h}^{\ell,m}_{\text{spin}}``; it is the family `ĥₛₚᵢₙ[ℓ, m]` below.
#
# The modes are those of the co-orbital frame of Section III A, whose axes are
# ``(\hat{n}, \hat{λ}, \hat{\ell})`` at each instant.  Body 1 therefore lies on the positive
# ``x`` axis, and no factor ``e^{-imΦ}`` of the orbital phase appears.  Below Eq. (A2) the
# paper relates this frame to the more common one, in which the orbit lies in the
# ``x``-``y`` plane and the observer in the ``y``-``z`` plane: the observer's azimuth in the
# co-orbital frame is ``\varphi = π/2 - Φ``, where ``Φ`` is the orbital phase in that common
# frame.
#
# Each mode is printed as two groups in braces.  The first group is unchanged by a
# reflection through the orbital plane, and the second changes sign.  The code keeps the two
# groups and writes a group printed as ``\{0\}`` as `0`.

# ## Domain
#
# Eqs. (A5) hold for orbits without eccentricity, with the spins in any direction.  They are
# the part of each mode that depends on the spins through 2PN, apart from the spin terms of
# the nonlinear memory, such as those of the (2,0) and (4,0) modes for aligned spins, which
# are absent from the metric perturbations from which Eqs. (A5) are derived.  Other papers
# supply the rest.
#
# Appendix A speaks of black holes, but through 2PN only the terms quadratic in the spins
# depend on the nature of the bodies, and the corrected code writes them with the effective
# spins, whose constants ``κ_1`` and ``κ_2`` describe other bodies as well.  The domain
# therefore names no kind of body.
#
# The text above Eq. (A2) takes these terms from the metric perturbations of
# [Kidder1995](@citet) and [BuonannoEtAl2012](@citet), which work in harmonic coordinates
# with spins of constant magnitude under the covariant supplementary condition, so the
# domain names both.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)

# ## The modes with ℓ = 2
#
# In Eqs. (A5a)–(A5e), the terms at 2PN that are quadratic in the spins are printed with
# only the cross terms of ``\vec{S}_1`` and ``\vec{S}_2``, as in Eq. (3.22h) of
# [Kidder1995](@citet), although the text above Eq. (A2) says that the terms in ``S_1^2``
# and ``S_2^2`` are included, and footnote 15 of [MitmanEtAl2022](@citet) reports a mistake
# in these terms.  The code multiplies each such term by ``ν/2`` and puts ``\vec{S}_0^+``
# and ``\vec{S}_0^-`` in place of ``\vec{S}_1`` and ``\vec{S}_2``, which leaves the cross
# terms unchanged and adds the squares.  The result agrees with the modes of the metric
# perturbation of Eq. (4.15) of [BuonannoEtAl2012](@citet), and for spins along
# ``\hat{\ell}`` the corrected term of the (2,2) mode is
# ``v^4 S^+_{0\ell} S^-_{0\ell} / M^4``, relative to the leading term, as their
# Eqs. (4.26) and (4.27b) give it.  The math blocks show the equations as printed, and a
# comment marks each corrected line of the code.
#
# [Eq. (A5a)](@id BoyleEtAl2014.Eq_A5a) gives the (2,−2) mode:
# ```math
# \begin{aligned}
# \hat{h}_{\text{spin}}^{2,-2}
# &= \left\{-\frac{2 v^3 \left(3 S_\ell + δ Σ_\ell\right)}{3 M^2}
#   + \frac{v^4 \left(-22 S_{1n} S_{2n} + 15 i S_{1λ} S_{2n} + 12 S_{1\ell} S_{2\ell}
#   + 15 i S_{1n} S_{2λ} + 10 S_{1λ} S_{2λ}\right)}{6 M^4 ν}\right\} \\
# &\quad + \left\{\frac{v^2 \left(Σ_λ - i Σ_n\right)}{2 M^2}
#   + \frac{v^4 \left[182 i δ S_n - 19 δ S_λ + 14 i (7 - 20 ν) Σ_n
#   - (5 - 43 ν) Σ_λ\right]}{84 M^2}\right\} .
# \end{aligned}
# ```
@pn_expression eq="A5a" ĥₛₚᵢₙ[2, -2] = @pn_expansion(
    (
        -2v^3 * (3Sₗ + δ * Σₗ) / (3M^2) +
        ν/2 * v^4 * (  # corrected
            -22S₀⁺ₙ * S₀⁻ₙ + 15im * S₀⁺λ * S₀⁻ₙ + 12S₀⁺ₗ * S₀⁻ₗ + 15im * S₀⁺ₙ * S₀⁻λ +
            10S₀⁺λ * S₀⁻λ
        ) / (6M^4 * ν)
    ) + (
        v^2 * (Σλ - im * Σₙ) / (2M^2) +
        v^4 * (182im * δ * Sₙ - 19δ * Sλ + 14im * (7 - 20ν)Σₙ - (5 - 43ν)Σλ) / (84M^2)
    )
)

# [Eq. (A5b)](@id BoyleEtAl2014.Eq_A5b) gives the (2,−1) mode:
# ```math
# \begin{aligned}
# \hat{h}_{\text{spin}}^{2,-1}
# &= \left\{-\frac{i v^2 Σ_\ell}{2 M^2}
#   + \frac{i v^4 \left[86 δ S_\ell + (79 - 139 ν) Σ_\ell\right]}{42 M^2}\right\} \\
# &\quad + \left\{\frac{v^3 \left(-25 S_n + 4 i S_λ - 13 δ Σ_n + 4 i δ Σ_λ\right)}{6 M^2}
#   + \frac{3 v^4 \left(S_{1\ell} S_{2n} + S_{1n} S_{2\ell}\right)}{2 M^4 ν}\right\} .
# \end{aligned}
# ```
@pn_expression eq="A5b" ĥₛₚᵢₙ[2, -1] = @pn_expansion(
    (
        -im * v^2 * Σₗ / (2M^2) +
        im * v^4 * (86δ * Sₗ + (79 - 139ν)Σₗ) / (42M^2)
    ) + (
        v^3 * (-25Sₙ + 4im * Sλ - 13δ * Σₙ + 4im * δ * Σλ) / (6M^2) +
        ν/2 * 3v^4 * (S₀⁺ₗ * S₀⁻ₙ + S₀⁺ₙ * S₀⁻ₗ) / (2M^4 * ν)  # corrected
    )
)

# [Eq. (A5c)](@id BoyleEtAl2014.Eq_A5c) gives the (2,0) mode:
# ```math
# \hat{h}_{\text{spin}}^{2,0} = \left\{\frac{\sqrt{\frac{2}{3}} v^4 \left(S_{1n} S_{2n}
#   - S_{1λ} S_{2λ}\right)}{M^4 ν}\right\} + \left\{\frac{i v^2 Σ_n}{\sqrt{6} M^2}
#   + \frac{i v^4 \left[255 δ S_n + (45 - 506 ν) Σ_n\right]}{21 \sqrt{6} M^2}\right\} .
# ```
@pn_expression eq="A5c" ĥₛₚᵢₙ[2, 0] = @pn_expansion(
    (
        ν/2 * √(2/3) * v^4 * (S₀⁺ₙ * S₀⁻ₙ - S₀⁺λ * S₀⁻λ) / (M^4 * ν)  # corrected
    ) + (
        im * v^2 * Σₙ / (√6 * M^2) +
        im * v^4 * (255δ * Sₙ + (45 - 506ν)Σₙ) / (21√6 * M^2)
    )
)

# [Eq. (A5d)](@id BoyleEtAl2014.Eq_A5d) gives the (2,1) mode:
# ```math
# \begin{aligned}
# \hat{h}_{\text{spin}}^{2,1}
# &= \left\{\frac{i v^2 Σ_\ell}{2 M^2}
#   - \frac{i v^4 \left[86 δ S_\ell + (79 - 139 ν) Σ_\ell\right]}{42 M^2}\right\} \\
# &\quad + \left\{\frac{v^3 \left(25 S_n + 4 i S_λ + 13 δ Σ_n + 4 i δ Σ_λ\right)}{6 M^2}
#   - \frac{3 v^4 \left(S_{1\ell} S_{2n} + S_{1n} S_{2\ell}\right)}{2 M^4 ν}\right\} .
# \end{aligned}
# ```
@pn_expression eq="A5d" ĥₛₚᵢₙ[2, 1] = @pn_expansion(
    (
        im * v^2 * Σₗ / (2M^2) -
        im * v^4 * (86δ * Sₗ + (79 - 139ν)Σₗ) / (42M^2)
    ) + (
        v^3 * (25Sₙ + 4im * Sλ + 13δ * Σₙ + 4im * δ * Σλ) / (6M^2) -
        ν/2 * 3v^4 * (S₀⁺ₗ * S₀⁻ₙ + S₀⁺ₙ * S₀⁻ₗ) / (2M^4 * ν)  # corrected
    )
)

# [Eq. (A5e)](@id BoyleEtAl2014.Eq_A5e) gives the (2,2) mode:
# ```math
# \begin{aligned}
# \hat{h}_{\text{spin}}^{2,2}
# &= \left\{-\frac{2 v^3 \left(3 S_\ell + δ Σ_\ell\right)}{3 M^2}
#   + \frac{v^4 \left(-22 S_{1n} S_{2n} - 15 i S_{1λ} S_{2n} + 12 S_{1\ell} S_{2\ell}
#   - 15 i S_{1n} S_{2λ} + 10 S_{1λ} S_{2λ}\right)}{6 M^4 ν}\right\} \\
# &\quad + \left\{-\frac{v^2 \left(Σ_λ + i Σ_n\right)}{2 M^2}
#   + \frac{v^4 \left[182 i δ S_n + 19 δ S_λ + 14 i (7 - 20 ν) Σ_n
#   + (5 - 43 ν) Σ_λ\right]}{84 M^2}\right\} .
# \end{aligned}
# ```
@pn_expression eq="A5e" ĥₛₚᵢₙ[2, 2] = @pn_expansion(
    (
        -2v^3 * (3Sₗ + δ * Σₗ) / (3M^2) +
        ν/2 * v^4 * (  # corrected
            -22S₀⁺ₙ * S₀⁻ₙ - 15im * S₀⁺λ * S₀⁻ₙ + 12S₀⁺ₗ * S₀⁻ₗ - 15im * S₀⁺ₙ * S₀⁻λ +
            10S₀⁺λ * S₀⁻λ
        ) / (6M^4 * ν)
    ) + (
        -v^2 * (Σλ + im * Σₙ) / (2M^2) +
        v^4 * (182im * δ * Sₙ + 19δ * Sλ + 14im * (7 - 20ν)Σₙ + (5 - 43ν)Σλ) / (84M^2)
    )
)

# ## The modes with ℓ = 3
#
# [Eq. (A5f)](@id BoyleEtAl2014.Eq_A5f) gives the (3,−3) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,-3} = \left\{\frac{3 i \sqrt{\frac{15}{14}} v^4 \left[7 δ S_\ell
#   + (3 - 9 ν) Σ_\ell\right]}{8 M^2}\right\} + \left\{-\frac{\sqrt{\frac{10}{21}} v^3
#   \left[S_n + i S_λ + δ \left(Σ_n + i Σ_λ\right)\right]}{M^2}\right\} .
# ```
@pn_expression eq="A5f" ĥₛₚᵢₙ[3, -3] = @pn_expansion(
    (3im * √(15/14) * v^4 * (7δ * Sₗ + (3 - 9ν)Σₗ) / (8M^2)) +
    (-√(10/21) * v^3 * (Sₙ + im * Sλ + δ * (Σₙ + im * Σλ)) / M^2)
)

# [Eq. (A5g)](@id BoyleEtAl2014.Eq_A5g) gives the (3,−2) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,-2} = \left\{-\frac{2 \sqrt{\frac{5}{7}} v^3 \left(S_\ell
#   + δ Σ_\ell\right)}{3 M^2}\right\} + \left\{\frac{\sqrt{\frac{5}{7}} v^4 \left[25 δ
#   \left(4 i S_n + S_λ\right) + 4 i (13 - 55 ν) Σ_n + (17 - 83 ν) Σ_λ\right]}
#   {24 M^2}\right\} .
# ```
@pn_expression eq="A5g" ĥₛₚᵢₙ[3, -2] = @pn_expansion(
    (-2√(5/7) * v^3 * (Sₗ + δ * Σₗ) / (3M^2)) +
    (√(5/7) * v^4 * (25δ * (4im * Sₙ + Sλ) + 4im * (13 - 55ν)Σₙ + (17 - 83ν)Σλ) / (24M^2))
)

# [Eq. (A5h)](@id BoyleEtAl2014.Eq_A5h) gives the (3,−1) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,-1} = \left\{\frac{i v^4 \left[δ S_\ell
#   + (5 - 15 ν) Σ_\ell\right]}{24 \sqrt{14} M^2}\right\}
#   + \left\{\frac{\sqrt{\frac{2}{7}} v^3
#   \left[S_n - i S_λ + δ \left(Σ_n - i Σ_λ\right)\right]}{3 M^2}\right\} .
# ```
@pn_expression eq="A5h" ĥₛₚᵢₙ[3, -1] = @pn_expansion(
    (im * v^4 * (δ * Sₗ + (5 - 15ν)Σₗ) / (24√14 * M^2)) +
    (√(2/7) * v^3 * (Sₙ - im * Sλ + δ * (Σₙ - im * Σλ)) / (3M^2))
)

# [Eq. (A5i)](@id BoyleEtAl2014.Eq_A5i) gives the (3,0) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,0} = \left\{0\right\} + \left\{-\frac{v^4 \left[17 δ S_λ
#   + (9 - 35 ν) Σ_λ\right]}{4 \sqrt{42} M^2}\right\} .
# ```
@pn_expression eq="A5i" ĥₛₚᵢₙ[3, 0] = @pn_expansion(
    0 +
    (-v^4 * (17δ * Sλ + (9 - 35ν)Σλ) / (4√42 * M^2))
)

# [Eq. (A5j)](@id BoyleEtAl2014.Eq_A5j) gives the (3,1) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,1} = \left\{\frac{i v^4 \left[δ S_\ell
#   + (5 - 15 ν) Σ_\ell\right]}{24 \sqrt{14} M^2}\right\}
#   + \left\{\frac{\sqrt{\frac{2}{7}} v^3
#   \left[S_n + i S_λ + δ \left(Σ_n + i Σ_λ\right)\right]}{3 M^2}\right\} .
# ```
@pn_expression eq="A5j" ĥₛₚᵢₙ[3, 1] = @pn_expansion(
    (im * v^4 * (δ * Sₗ + (5 - 15ν)Σₗ) / (24√14 * M^2)) +
    (√(2/7) * v^3 * (Sₙ + im * Sλ + δ * (Σₙ + im * Σλ)) / (3M^2))
)

# [Eq. (A5k)](@id BoyleEtAl2014.Eq_A5k) gives the (3,2) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,2} = \left\{\frac{2 \sqrt{\frac{5}{7}} v^3 \left(S_\ell
#   + δ Σ_\ell\right)}{3 M^2}\right\} + \left\{\frac{\sqrt{\frac{5}{7}} v^4 \left[25 δ
#   \left(-4 i S_n + S_λ\right) - 4 i (13 - 55 ν) Σ_n + (17 - 83 ν) Σ_λ\right]}
#   {24 M^2}\right\} .
# ```
@pn_expression eq="A5k" ĥₛₚᵢₙ[3, 2] = @pn_expansion(
    (2√(5/7) * v^3 * (Sₗ + δ * Σₗ) / (3M^2)) +
    (√(5/7) * v^4 * (25δ * (-4im * Sₙ + Sλ) - 4im * (13 - 55ν)Σₙ + (17 - 83ν)Σλ) / (24M^2))
)

# [Eq. (A5l)](@id BoyleEtAl2014.Eq_A5l) gives the (3,3) mode:
# ```math
# \hat{h}_{\text{spin}}^{3,3} = \left\{\frac{3 i \sqrt{\frac{15}{14}} v^4 \left[7 δ S_\ell
#   + (3 - 9 ν) Σ_\ell\right]}{8 M^2}\right\} + \left\{-\frac{\sqrt{\frac{10}{21}} v^3
#   \left[S_n - i S_λ + δ \left(Σ_n - i Σ_λ\right)\right]}{M^2}\right\} .
# ```
@pn_expression eq="A5l" ĥₛₚᵢₙ[3, 3] = @pn_expansion(
    (3im * √(15/14) * v^4 * (7δ * Sₗ + (3 - 9ν)Σₗ) / (8M^2)) +
    (-√(10/21) * v^3 * (Sₙ - im * Sλ + δ * (Σₙ - im * Σλ)) / M^2)
)

# ## The modes with ℓ = 4
#
# [Eq. (A5m)](@id BoyleEtAl2014.Eq_A5m) gives the (4,−4) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,-4} = \left\{0\right\} + \left\{-\frac{9 \sqrt{\frac{5}{7}} v^4
#   \left[δ \left(S_λ - i S_n\right) + (1 - 3 ν) \left(Σ_λ - i Σ_n\right)\right]}
#   {8 M^2}\right\} .
# ```
@pn_expression eq="A5m" ĥₛₚᵢₙ[4, -4] = @pn_expansion(
    0 +
    (-9√(5/7) * v^4 * (δ * (Sλ - im * Sₙ) + (1 - 3ν) * (Σλ - im * Σₙ)) / (8M^2))
)

# [Eq. (A5n)](@id BoyleEtAl2014.Eq_A5n) gives the (4,−3) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,-3} = \left\{\frac{9 i \sqrt{\frac{5}{14}} v^4 \left[δ S_\ell
#   + (1 - 3 ν) Σ_\ell\right]}{8 M^2}\right\} + \left\{0\right\} .
# ```
@pn_expression eq="A5n" ĥₛₚᵢₙ[4, -3] = @pn_expansion(
    (9im * √(5/14) * v^4 * (δ * Sₗ + (1 - 3ν)Σₗ) / (8M^2)) +
    0
)

# [Eq. (A5o)](@id BoyleEtAl2014.Eq_A5o) gives the (4,−2) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,-2} = \left\{0\right\} + \left\{-\frac{\sqrt{5} v^4 \left[δ
#   \left(13 S_λ + 14 i S_n\right) + (1 - 3 ν) (13 Σ_λ + 14 i Σ_n)\right]}
#   {168 M^2}\right\} .
# ```
@pn_expression eq="A5o" ĥₛₚᵢₙ[4, -2] = @pn_expansion(
    0 +
    (-√5 * v^4 * (δ * (13Sλ + 14im * Sₙ) + (1 - 3ν) * (13Σλ + 14im * Σₙ)) / (168M^2))
)

# [Eq. (A5p)](@id BoyleEtAl2014.Eq_A5p) gives the (4,−1) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,-1} = \left\{-\frac{i \sqrt{\frac{5}{2}} v^4 \left[δ S_\ell
#   + (1 - 3 ν) Σ_\ell\right]}{168 M^2}\right\} + \left\{0\right\} .
# ```
@pn_expression eq="A5p" ĥₛₚᵢₙ[4, -1] = @pn_expansion(
    (-im * √(5/2) * v^4 * (δ * Sₗ + (1 - 3ν)Σₗ) / (168M^2)) +
    0
)

# [Eq. (A5q)](@id BoyleEtAl2014.Eq_A5q) gives the (4,0) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,0} = \left\{0\right\} + \left\{\frac{i v^4 \left[δ S_n
#   + (1 - 3 ν) Σ_n\right]}{84 \sqrt{2} M^2}\right\} .
# ```
@pn_expression eq="A5q" ĥₛₚᵢₙ[4, 0] = @pn_expansion(
    0 +
    (im * v^4 * (δ * Sₙ + (1 - 3ν)Σₙ) / (84√2 * M^2))
)

# [Eq. (A5r)](@id BoyleEtAl2014.Eq_A5r) gives the (4,1) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,1} = \left\{\frac{i \sqrt{\frac{5}{2}} v^4 \left[δ S_\ell
#   + (1 - 3 ν) Σ_\ell\right]}{168 M^2}\right\} + \left\{0\right\} .
# ```
@pn_expression eq="A5r" ĥₛₚᵢₙ[4, 1] = @pn_expansion(
    (im * √(5/2) * v^4 * (δ * Sₗ + (1 - 3ν)Σₗ) / (168M^2)) +
    0
)

# [Eq. (A5s)](@id BoyleEtAl2014.Eq_A5s) gives the (4,2) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,2} = \left\{0\right\} + \left\{\frac{\sqrt{5} v^4 \left[δ
#   \left(13 S_λ - 14 i S_n\right) + (1 - 3 ν) \left(13 Σ_λ - 14 i Σ_n\right)\right]}
#   {168 M^2}\right\} .
# ```
@pn_expression eq="A5s" ĥₛₚᵢₙ[4, 2] = @pn_expansion(
    0 +
    (√5 * v^4 * (δ * (13Sλ - 14im * Sₙ) + (1 - 3ν) * (13Σλ - 14im * Σₙ)) / (168M^2))
)

# [Eq. (A5t)](@id BoyleEtAl2014.Eq_A5t) gives the (4,3) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,3} = \left\{-\frac{9 i \sqrt{\frac{5}{14}} v^4 \left[δ S_\ell
#   + (1 - 3 ν) Σ_\ell\right]}{8 M^2}\right\} + \left\{0\right\} .
# ```
@pn_expression eq="A5t" ĥₛₚᵢₙ[4, 3] = @pn_expansion(
    (-9im * √(5/14) * v^4 * (δ * Sₗ + (1 - 3ν)Σₗ) / (8M^2)) +
    0
)

# [Eq. (A5u)](@id BoyleEtAl2014.Eq_A5u) gives the (4,4) mode:
# ```math
# \hat{h}_{\text{spin}}^{4,4} = \left\{0\right\} + \left\{\frac{9 \sqrt{\frac{5}{7}} v^4
#   \left[δ \left(S_λ + i S_n\right) + (1 - 3 ν) (Σ_λ + i Σ_n)\right]}{8 M^2}\right\} .
# ```
@pn_expression eq="A5u" ĥₛₚᵢₙ[4, 4] = @pn_expansion(
    0 +
    (9√(5/7) * v^4 * (δ * (Sλ + im * Sₙ) + (1 - 3ν) * (Σλ + im * Σₙ)) / (8M^2))
)

# ## The other modes
#
# The paper gives the spin terms of every mode with ``\ell \le 4``, those with negative
# ``m`` included, and of no other mode, so every other member of the family is zero.
## This generic expression provides values for all members not given explicitly above.
@pn_expression ĥₛₚᵢₙ[ℓ, m] = 0

#-
end # module BoyleEtAl2014

@testitem "Boyle et al. (2014) upholds the contract of a reference module" setup = [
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
    # outside.  The domain admits any bodies, but the effective spins of Buonanno et al.
    # (2012) raise a `DomainError` when `κ₁ * κ₂ > 1`, as for a neutron star, so the only
    # sample inside with stars is `small_κ`, whose `κ₁ κ₂ < 1`.  The modes are evaluated
    # through `ℓ = 8`.
    using PostNewtonian: check_reference, BoyleEtAl2014
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, small_κ, eccentric
    using .ReferenceSamples: harmonic, adm, canonical

    @test isempty(
        check_reference(
            BoyleEtAl2014,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            small_κ => harmonic;
            outside=(
                eccentric => harmonic, aligned_spins => adm, aligned_spins => canonical
            ),
        ),
    )
end
