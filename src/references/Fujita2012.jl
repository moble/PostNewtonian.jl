# # Fujita (2012)
#
# [Fujita2012](@Citet) computes the gravitational waves from a particle on a circular orbit
# around a Schwarzschild black hole to 22PN order.  This page transcribes the energy flux
# through 7PN, which Appendix A of arXiv:1211.5535v1 prints with exact coefficients.
# Appendix B prints the flux through 22PN with decimal coefficients, on pages 16 to 20, and
# is not transcribed.

@formulas module Fujita2012

# ## Notation
#
# The paper sets ``c = G = 1`` (end of Section 1).  The abstract and Section 1 describe a
# compact object of mass ``μ`` on a circular orbit around a Schwarzschild black hole of mass
# ``M``, with ``μ \ll M``.  In the limit of a test mass, ``M`` is the total mass and ``μ``
# is the reduced mass, which are the package's `M` and `μ`.
#
# Eq. (2·7) gives the frequency ``Ω = \sqrt{M / r_0^3}`` of an orbit of radius ``r_0``, and
# the text below Eq. (2·12) defines ``v = (M / r_0)^{1/2}``, so that ``v = (M Ω)^{1/3}``.
# The waves of the mode ``(ℓ, m)`` have the frequency ``m Ω`` (below Eq. (2·12)), so the
# orbital frequency is half the frequency of the (2,2) mode, and the paper's ``v`` is the
# package's `v`.  The abstract counts orders as the package does: 22PN is ``v^{44}`` beyond
# the leading term.
import PostNewtonian: v

# Eq. (2·11) defines ``dE/dt`` as the luminosity of the waves, which is the energy radiated
# to infinity in unit time.  It is positive, as the package's flux `ℱ` is, and unlike the
# ``\dot{E}`` of [VinesEtAl2011](@citet).  Appendix A writes it relative to the Newtonian
# flux ``(dE/dt)_N``, but the paper never gives the expression for ``(dE/dt)_N``.  It refers
# only to [SasakiTagoshi2003](@citet): Section 2 says that it follows the notation of that
# review, and the review's [Eq. (156)](@ref SasakiTagoshi2003.Eq_156) defines
# ``(dE/dt)_N`` as the quadrupole luminosity ``(32/5) (μ/M)^2 x^{10}``, with their
# ``x \equiv (M Ω_φ)^{1/3}`` equal to this paper's ``v``.  Since ``μ/M = ν``, this is the
# leading factor ``(32/5) ν^2 v^{10}`` of the package's flux.  The module imports it from
# the page of that review.
import ..SasakiTagoshi2003: Ė_N

# ## Domain
#
# The formula holds for orbits without eccentricity.  It is the limit of a test mass around
# a black hole without spin, so it omits the terms that depend on the spins and those that
# depend on the ratio of the masses beyond the factor ``(dE/dt)_N``, which other papers
# supply.
#
# The paper works in Schwarzschild coordinates, with ``v = (M/r_0)^{1/2}`` for an orbit of
# radius ``r_0`` (Section 2), but Eq. (2·7) makes ``Ω = (M/r_0^3)^{1/2}`` the orbital
# frequency seen from infinity, so ``v = (MΩ)^{1/3}``.  The flux therefore depends only on
# that frequency, and the domain names no coordinates.  The flux does not involve the
# spins, so the domain names no spin variables.
iscompatible(binary, approximation) = isnoneccentric(binary)

# ## The energy flux
#
# The equation of Appendix A, which has no number, gives the flux through 7PN:
# ```math
# \begin{aligned}
# \frac{dE}{dt} = \left(\frac{dE}{dt}\right)_N \Bigg[ & 1 - \frac{1247}{336} v^2
#   + 4 π v^3 - \frac{44711}{9072} v^4 - \frac{8191}{672} π v^5 \\
# &+ \biggl\{\frac{6643739519}{69854400} - \frac{1712}{105} γ - \frac{3424}{105} \ln(2)
#   + \frac{16}{3} π^2 - \frac{1712}{105} \ln(v)\biggr\} v^6 - \frac{16285}{504} π v^7 \\
# &+ \biggl\{-\frac{323105549467}{3178375200} + \frac{232597}{4410} γ
#   + \frac{39931}{294} \ln(2) - \frac{1369}{126} π^2 - \frac{47385}{1568} \ln(3) \\
# &\qquad + \frac{232597}{4410} \ln(v)\biggr\} v^8 \\
# &+ \biggl\{\frac{265978667519}{745113600} π - \frac{13696}{105} \ln(2) π
#   - \frac{6848}{105} π γ - \frac{6848}{105} π \ln(v)\biggr\} v^9 \\
# &+ \biggl\{-\frac{2500861660823683}{2831932303200} + \frac{916628467}{7858620} γ
#   - \frac{83217611}{1122660} \ln(2) - \frac{424223}{6804} π^2 \\
# &\qquad + \frac{47385}{196} \ln(3) + \frac{916628467}{7858620} \ln(v)\biggr\} v^{10} \\
# &+ \biggl\{\frac{177293}{1176} π γ + \frac{8521283}{17640} \ln(2) π
#   + \frac{8399309750401}{101708006400} π - \frac{142155}{784} π \ln(3) \\
# &\qquad + \frac{177293}{1176} π \ln(v)\biggr\} v^{11} \\
# &+ \biggl\{-\frac{256}{45} π^4 - \frac{37744140625}{260941824} \ln(5)
#   + \frac{2067586193789233570693}{602387400044430000} \\
# &\qquad - \frac{246137536815857}{157329572400} γ - \frac{27392}{105} ζ(3)
#   - \frac{437114506833}{789268480} \ln(3) \\
# &\qquad - \frac{271272899815409}{157329572400} \ln(2) + \frac{5861888}{11025} \ln(2) γ
#   - \frac{54784}{315} \ln(2) π^2 \\
# &\qquad + \frac{3803225263}{10478160} π^2 - \frac{27392}{315} π^2 γ
#   + \frac{5861888}{11025} \ln(2)^2 + \frac{1465472}{11025} γ^2 \\
# &\qquad + \biggl(\frac{2930944}{11025} γ - \frac{27392}{315} π^2
#   - \frac{246137536815857}{157329572400} + \frac{5861888}{11025} \ln(2)\biggr) \ln(v) \\
# &\qquad + \frac{1465472}{11025} \ln(v)^2\biggr\} v^{12} \\
# &+ \biggl\{\frac{300277177}{436590} π γ - \frac{81605095538444363}{20138185267200} π
#   - \frac{42817273}{71442} \ln(2) π \\
# &\qquad + \frac{142155}{98} π \ln(3) + \frac{300277177}{436590} π \ln(v)\biggr\} v^{13} \\
# &+ \biggl\{\frac{531077}{2205} ζ(3) + \frac{19402232550751339}{17896238860500} \ln(2) \\
# &\qquad + \frac{58327313257446476199371189}{8332222517414555760000}
#   + \frac{128223}{245} \ln(2) π^2 - \frac{9523}{945} π^4 \\
# &\qquad - \frac{5811697}{2450} \ln(2)^2 + \frac{1848015}{2744} γ \ln(3)
#   - \frac{471188717}{231525} \ln(2) γ \\
# &\qquad - \frac{6136997968378863}{1256910054400} \ln(3)
#   + \frac{9926708984375}{5088365568} \ln(5) \\
# &\qquad + \frac{1848015}{2744} \ln(2) \ln(3) - \frac{142155}{392} \ln(3) π^2
#   + \frac{9640384387033067}{17896238860500} γ \\
# &\qquad - \frac{52525903}{154350} γ^2 + \frac{531077}{6615} π^2 γ
#   + \frac{2621359845833}{2383781400} π^2 + \frac{1848015}{5488} \ln(3)^2 \\
# &\qquad + \biggl(\frac{9640384387033067}{17896238860500} - \frac{471188717}{231525} \ln(2)
#   + \frac{531077}{6615} π^2 - \frac{52525903}{77175} γ \\
# &\qquad + \frac{1848015}{2744} \ln(3)\biggr) \ln(v)
#   - \frac{52525903}{154350} \ln(v)^2\biggr\} v^{14} \Bigg] ,
# \end{aligned}
# ```
# where ``γ`` is Euler's constant, which the code writes `γₑ`, and ``ζ`` is the Riemann zeta
# function.
@pn_expression Ė =
    Ė_N * @pn_expansion(
        1 -
        1247/336 * v^2 +
        4π * v^3 -
        44711/9072 * v^4 -
        8191/672 * π * v^5 +
        (
            6643739519/69854400 - 1712/105 * γₑ - 3424/105 * ln(2) + 16/3 * π^2 -
            1712/105 * ln(v)
        )v^6 -
        16285/504 * π * v^7 +
        (
            -323105549467/3178375200 + 232597/4410 * γₑ + 39931/294 * ln(2) -
            1369/126 * π^2 - 47385/1568 * ln(3) +
            232597/4410 * ln(v)
        )v^8 +
        (
            265978667519/745113600 * π - 13696/105 * ln(2) * π - 6848/105 * π * γₑ -
            6848/105 * π * ln(v)
        )v^9 +
        (
            -2500861660823683/2831932303200 + 916628467/7858620 * γₑ -
            83217611/1122660 * ln(2) - 424223/6804 * π^2 +
            47385/196 * ln(3) + 916628467/7858620 * ln(v)
        )v^10 +
        (
            177293/1176 * π * γₑ + 8521283/17640 * ln(2) * π +
            8399309750401/101708006400 * π - 142155/784 * π * ln(3) +
            177293/1176 * π * ln(v)
        )v^11 +
        (
            -256/45 * π^4 - 37744140625/260941824 * ln(5) +
            2067586193789233570693/602387400044430000 -
            246137536815857/157329572400 * γₑ - 27392/105 * ζ(3) -
            437114506833/789268480 * ln(3) -
            271272899815409/157329572400 * ln(2) + 5861888/11025 * ln(2) * γₑ -
            54784/315 * ln(2) * π^2 +
            3803225263/10478160 * π^2 - 27392/315 * π^2 * γₑ + 5861888/11025 * ln(2)^2 +
            1465472/11025 * γₑ^2 +
            (
                2930944/11025 * γₑ - 27392/315 * π^2 - 246137536815857/157329572400 +
                5861888/11025 * ln(2)
            )ln(v) +
            1465472/11025 * ln(v)^2
        )v^12 +
        (
            300277177/436590 * π * γₑ - 81605095538444363/20138185267200 * π -
            42817273/71442 * ln(2) * π +
            142155/98 * π * ln(3) + 300277177/436590 * π * ln(v)
        )v^13 +
        (
            531077/2205 * ζ(3) + 19402232550751339/17896238860500 * ln(2) +
            58327313257446476199371189/8332222517414555760000 +
            128223/245 * ln(2) * π^2 - 9523/945 * π^4 -
            5811697/2450 * ln(2)^2 + 1848015/2744 * γₑ * ln(3) -
            471188717/231525 * ln(2) * γₑ -
            6136997968378863/1256910054400 * ln(3) + 9926708984375/5088365568 * ln(5) +
            1848015/2744 * ln(2) * ln(3) - 142155/392 * ln(3) * π^2 +
            9640384387033067/17896238860500 * γₑ -
            52525903/154350 * γₑ^2 + 531077/6615 * π^2 * γₑ +
            2621359845833/2383781400 * π^2 + 1848015/5488 * ln(3)^2 +
            (
                9640384387033067/17896238860500 - 471188717/231525 * ln(2) +
                531077/6615 * π^2 - 52525903/77175 * γₑ +
                1848015/2744 * ln(3)
            )ln(v) -
            52525903/154350 * ln(v)^2
        )v^14
    )

#-
end # module Fujita2012

@testitem "Fujita (2012) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits any orbit without eccentricity and doesn't require a particular
    # convention, so precessing binaries and a sample in ADM coordinates are inside, and an
    # eccentric binary is outside.
    using PostNewtonian: check_reference, Fujita2012
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, eccentric
    using .ReferenceSamples: harmonic, adm

    @test isempty(
        check_reference(
            Fujita2012,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm;
            outside=(eccentric => harmonic,),
        ),
    )
end
