# # Favata (2008)
#
# [Favata2008](@Citet) computes the nonlinear memory in the gravitational waves of a
# quasicircular inspiral of two bodies without spins, through 3PN.  Combined with the
# oscillatory modes of [BlanchetEtAl2008](@citet), its results complete the modes of such a
# binary at that order.  This page transcribes the modes with ``m = 0`` that the paper
# gives, from Sections IV and V A of arXiv:0812.0069v2.

@formulas module Favata2008

# ## Notation
#
# Section I D sets ``G = c = 1`` and writes ``O(n)`` for terms of relative order ``c^{-n}``.
# To avoid confusion with the index ``m`` of a mode, it writes ``M \equiv m_1 + m_2`` for
# the sum of the masses, which it distinguishes from the ADM mass ``\mathcal{M}``.
# Section I A defines ``η = m_1 m_2 / M^2``, which is the package's `ν`.
import PostNewtonian: ν as η

# Section III B defines ``x \equiv (M ω)^{2/3}`` from the orbital frequency ``ω``.  The
# package's `x` is defined from half the frequency of the (2,2) mode, which differs from
# ``ω`` only at 4PN, beyond the terms of this paper.
import PostNewtonian: x

# Section II A follows [Kidder2007](@citet) in defining the polarizations with the
# transverse vectors ``\vec{P} = \vec{e}_Θ`` and ``\vec{Q} = \vec{e}_Φ``, and Eq. (2.6)
# expands ``h_+ - i h_\times`` in spin-weighted harmonics of weight ``-2``, with
# coefficients ``h^{l,m}``.  Footnote 8 notes that the modes of Blanchet and collaborators
# have the opposite sign.  Eq. (4.1) factors the memory part of each mode with ``m = 0`` as
# ```math
# h_{l0}^{(\mathrm{mem})} = \frac{α}{\sqrt{2} R} U_{l0}^{(\mathrm{mem})}
#   = 8 \sqrt{\frac{π}{5}} \frac{η M x}{R} \hat{H}_{l0} ,
# ```
# where ``R`` is the distance to the source.  This page transcribes the dimensionless
# ``\hat{H}_{l0}``, and the package applies the factor in front where it assembles the
# strain.  A mode with ``m = 0`` has no phase factor, so no phase variable enters this page.
# [Eq. (4.2)](@id Favata2008.Eq_4_2) gives the sign:
# ```math
# α = \left\{ \begin{array}{l} (+1) \;\;\; \text{for the Kidder convention}, \\
#   (-1) \;\;\; \text{for the Blanchet et al. convention}. \end{array} \right.
# ```
# The code takes ``α = +1``, the convention of Section II A, which gives the modes the
# package's sign.  Below Eqs. (4.3), the paper notes that ``α = -1`` makes its modes combine
# directly with those of [BlanchetEtAl2008](@citet).
@variable eq="4_2" α = 1

# ## Domain
#
# The modes of this page are those of a quasicircular inspiral of bodies without spins.
# They are the part of each mode that does not depend on the spins, so they hold with the
# spins in any direction, on orbits without eccentricity, and other papers supply the terms
# that depend on the spins.
#
# The paper works in harmonic gauge (Section I A), but the modes are functions of ``x`` and
# ``η`` alone, so the domain names no coordinates.  The modes do not involve the spins, so
# the domain names no spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The memory modes
#
# Eqs. (4.3) give the modes with ``m = 0`` and even ``l`` through 3PN.  Below them, the
# paper notes that the memory is the whole of each of these modes.  The code groups the
# digits of a long number with underscores, where the paper prints thin spaces.
#
# [Eq. (4.3a)](@id Favata2008.Eq_4_3a) gives the (2,0) mode:
# ```math
# \begin{aligned}
# \hat{H}_{2,0} = α \frac{5}{14 \sqrt{6}} \Bigg\{ & 1
#   + x \left(-\frac{4075}{4032} + \frac{67}{48} η\right)
#   + x^2 \left(-\frac{151\,877\,213}{67\,060\,224} - \frac{123\,815}{44\,352} η
#   + \frac{205}{352} η^2\right)
#   + π x^{5/2} \left(-\frac{253}{336} + \frac{253}{84} η\right) \\
# &+ x^3 \left[-\frac{4\,397\,711\,103\,307}{532\,580\,106\,240}
#   + \left(\frac{700\,464\,542\,023}{13\,948\,526\,592} - \frac{205}{96} π^2\right) η
#   + \frac{69\,527\,951}{166\,053\,888} η^2 + \frac{1\,321\,981}{5\,930\,496} η^3\right]
#   + O(7) \Bigg\} .
# \end{aligned}
# ```
@pn_expression eq="4_3a" Ĥ[2, 0] =
    α * 5/(14√6) * @pn_expansion(
        1 +
        x * (-4075/4032 + 67/48 * η) +
        x^2 * (-151_877_213/67_060_224 - 123_815/44_352 * η + 205/352 * η^2) +
        π * x^(5/2) * (-253/336 + 253/84 * η) +
        x^3 * (
            -4_397_711_103_307/532_580_106_240 +
            (700_464_542_023/13_948_526_592 - 205/96 * π^2)η +
            69_527_951/166_053_888 * η^2 +
            1_321_981/5_930_496 * η^3
        )
    )

# [Eq. (4.3b)](@id Favata2008.Eq_4_3b) gives the (4,0) mode:
# ```math
# \begin{aligned}
# \hat{H}_{4,0} = α \frac{1}{504 \sqrt{2}} \Bigg\{ & 1
#   + x \left(-\frac{180\,101}{29\,568} + \frac{27\,227}{1056} η\right)
#   + x^2 \left(\frac{2\,201\,411\,267}{158\,505\,984} - \frac{34\,829\,479}{432\,432} η
#   + \frac{844\,951}{27\,456} η^2\right) \\
# &+ π x^{5/2} \left(-\frac{13\,565}{1232} + \frac{13\,565}{308} η\right)
#   + x^3 \Bigg[\frac{15\,240\,463\,356\,751}{781\,117\,489\,152}
#   + \left(-\frac{1\,029\,744\,557\,245}{27\,897\,053\,184}
#   - \frac{205}{96} π^2\right) η \\
# &- \frac{4\,174\,614\,175}{36\,900\,864} η^2
#   + \frac{221\,405\,645}{11\,860\,992} η^3\Bigg] + O(7) \Bigg\} .
# \end{aligned}
# ```
@pn_expression eq="4_3b" Ĥ[4, 0] =
    α * 1/(504√2) * @pn_expansion(
        1 +
        x * (-180_101/29_568 + 27_227/1056 * η) +
        x^2 * (2_201_411_267/158_505_984 - 34_829_479/432_432 * η + 844_951/27_456 * η^2) +
        π * x^(5/2) * (-13_565/1232 + 13_565/308 * η) +
        x^3 * (
            15_240_463_356_751/781_117_489_152 +
            (-1_029_744_557_245/27_897_053_184 - 205/96 * π^2)η -
            4_174_614_175/36_900_864 * η^2 +
            221_405_645/11_860_992 * η^3
        )
    )

# Eqs. (4.3c) to (4.3e) print a power of ``x`` in front of the brackets.  The code puts that
# power inside the expansion, so that the orders of every mode are counted from the factor
# of Eq. (4.1); the leading term of the (6,0) mode, for example, is of order 1PN.
#
# [Eq. (4.3c)](@id Favata2008.Eq_4_3c) gives the (6,0) mode:
# ```math
# \begin{aligned}
# \hat{H}_{6,0} = -α \frac{4195}{1\,419\,264 \sqrt{273}} \, x \Bigg[ & 1
#   - \frac{3612}{839} η
#   + x \left(-\frac{45\,661\,561}{6\,342\,840} + \frac{101\,414}{2517} η
#   - \frac{48\,118}{839} η^2\right)
#   + π x^{3/2} \left(\frac{1248}{839} - \frac{4992}{839} η\right) \\
# &+ x^2 \left(\frac{3\,012\,132\,889\,099}{144\,921\,208\,320}
#   - \frac{27\,653\,500\,031}{191\,694\,720} η + \frac{1\,317\,967\,427}{4\,107\,744} η^2
#   - \frac{24\,793\,657}{342\,312} η^3\right) + O(5) \Bigg] .
# \end{aligned}
# ```
@pn_expression eq="4_3c" Ĥ[6, 0] =
    -α * 4195/(1_419_264√273) * @pn_expansion(x * (
        1 - 3612/839 * η +
        x * (-45_661_561/6_342_840 + 101_414/2517 * η - 48_118/839 * η^2) +
        π * x^(3/2) * (1248/839 - 4992/839 * η) +
        x^2 * (
            3_012_132_889_099/144_921_208_320 -
            27_653_500_031/191_694_720 * η +
            1_317_967_427/4_107_744 * η^2 -
            24_793_657/342_312 * η^3
        )
    ))

# [Eq. (4.3d)](@id Favata2008.Eq_4_3d) gives the (8,0) mode:
# ```math
# \begin{aligned}
# \hat{H}_{8,0} = α \frac{75\,601}{213\,497\,856 \sqrt{119}} \, x^2 \Bigg[ & 1
#   - \frac{452\,070}{75\,601} η + \frac{733\,320}{75\,601} η^2 \\
# &+ x \left(-\frac{265\,361\,599}{33\,869\,248}
#   + \frac{18\,177\,898\,147}{321\,757\,856} η - \frac{722\,521\,125}{5\,745\,676} η^2
#   + \frac{261\,283\,995}{2\,872\,838} η^3\right) + O(3) \Bigg] .
# \end{aligned}
# ```
@pn_expression eq="4_3d" Ĥ[8, 0] =
    α * 75_601/(213_497_856√119) * @pn_expansion(x^2 * (
        1 - 452_070/75_601 * η + 733_320/75_601 * η^2 +
        x * (
            -265_361_599/33_869_248 +
            18_177_898_147/321_757_856 * η -
            722_521_125/5_745_676 * η^2 +
            261_283_995/2_872_838 * η^3
        )
    ))

# [Eq. (4.3e)](@id Favata2008.Eq_4_3e) gives the (10,0) mode:
# ```math
# \hat{H}_{10\,0} = -α \frac{525\,221}{6\,452\,379\,648 \sqrt{154}} \, x^3 \left[1
#   - \frac{79\,841\,784}{9\,979\,199} η + \frac{198\,570\,240}{9\,979\,199} η^2
#   - \frac{172\,307\,520}{9\,979\,199} η^3 + O(2)\right] .
# ```
@pn_expression eq="4_3e" Ĥ[10, 0] =
    -α * 525_221/(6_452_379_648√154) * @pn_expansion(x^3 * (
        1 - 79_841_784/9_979_199 * η + 198_570_240/9_979_199 * η^2 -
        172_307_520/9_979_199 * η^3
    ))

# ## The (3,0) mode
#
# Section V A describes a nonlinear, nonhereditary term that enters the (3,0) mode at
# 2.5PN.  [Eq. (5.8)](@id Favata2008.Eq_5_8) gives it in the notation of Section IV, from
# Eq. (9.4g) of [BlanchetEtAl2008](@citet):
# ```math
# \hat{H}_{3,0} = α \frac{2}{5} i \sqrt{\frac{6}{7}} x^{5/2} η .
# ```
# With ``α = -1``, this is the (3,0) mode of [Eq. (329f)](@ref Blanchet2013.Eq_329f) of
# [Blanchet2013](@citet), whose page leaves the modes with ``m = 0`` to this one.  The paper
# prints no brackets here, so the whole printed term is the expansion, as on that page.
@pn_expression eq="5_8" Ĥ[3, 0] = @pn_expansion(α * 2/5 * im * √(6/7) * x^(5/2) * η)

# ## The other modes
#
# Section III B explains that, for an orbit in the ``x``-``y`` plane, only the modes with
# ``m = 0`` have a nonoscillatory memory, so the paper computes only those, and that the
# modes with ``l > 10`` enter only beyond 3PN.  The paper does not compute the oscillatory
# part of the memory, which enters the other modes from 2.5PN.  Below Eqs. (4.3), it notes
# that with ``α = -1`` its modes combine with Eqs. (9.4) of [BlanchetEtAl2008](@citet) to
# give every mode through 3PN, and Eq. (B4) quotes their (2,2) mode for reference.  The
# paper therefore adds nothing to the other modes, so the general member of the family is
# zero, and the rule of Eq. (2.12) for negative ``m`` gives zero as well.
## This generic expression provides values for all members not given explicitly above.
@pn_expression Ĥ[l, m] = 0

#-
end # module Favata2008

@testitem "Favata (2008) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The modes of the memory hold for orbits without eccentricity, with spins in any
    # direction, and the domain doesn't require a particular convention, so precessing
    # binaries and a sample in ADM coordinates are inside, and an eccentric binary is
    # outside.  The modes are evaluated through `ℓ = 8`, together with the paper's (10,0)
    # mode.
    using PostNewtonian: check_reference, Favata2008
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            Favata2008,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
