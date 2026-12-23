# Parameters by which bodies differ from point masses.
#
# These include the tidal deformabilities `Λ₁` and `Λ₂` and their combination `Λ̃`, and the
# constants `κ₁`, `κ₂`, `λ₁`, and `λ₂` of the quadrupole and the octupole that the spins
# induce.
#
# Each parameter is declared here without a formula, and `binaries/bodies.jl` gives it a
# formula for each kind of body.

"""
    Λ₁(binary)
    Lambda1(binary)

The dimensionless tidal deformability of body 1,
``Λ_1 = \\frac{2}{3} k_2 \\left(\\frac{c^2 R_1}{G M_1}\\right)^5``, where ``k_2`` is the
quadrupolar Love number of the body and ``R_1`` its radius.  It is 0 for a black hole.

It is Eq. (18) of [AbacEtAl2025](@cite).  A tidal field ``\\mathcal{E}_{ij}`` induces in
the body the quadrupole ``Q_{ij} = -λ \\mathcal{E}_{ij}``, which enters the Newtonian
potential as in Eq. (17), which cites [Thorne1997](@citet).  In terms of this ``λ``,
``Λ_1 = c^{10} λ / (G^4 M_1^5)``.  This ``λ`` is unrelated to [`λ₁`](@ref).  The LVK cites
[FlanaganHinderer2007](@citet) for its effect on the waves.  It doesn't have a formula
here: the file of the bodies gives it one for each kind of body, or the approximation
replaces it.
"""
@variable Λ₁, Lambda1
dimension(::typeof(Λ₁)) = Dimensionless

"""
    Λ₂(binary)
    Lambda2(binary)

The dimensionless tidal deformability of body 2.  It is defined as [`Λ₁`](@ref) is.
"""
@variable Λ₂, Lambda2
dimension(::typeof(Λ₂)) = Dimensionless

"""
    κ₁(binary)
    kappa1(binary)

The constant of the quadrupole that the spin of body 1 induces, defined by
``Q = -κ_1 S^2 / (M_1 c^2)``, where ``S`` is the angular momentum of the body.  With the
package's spin, which is `c` times the angular momentum, this is
``Q = -κ_1 |\\vec{S}_1|^2 / (M_1 c^4)``.  It is 1 for a black hole.

It is Eq. (21) of [AbacEtAl2025](@cite), which cites [Poisson1997](@citet), and
[Thorne1980](@citet) for the value of a black hole.  It is the ``κ`` of Eq. (4.7) of
[Marsat2014](@citet) and of Eq. (2.5) of [BoheEtAl2015](@citet), the ``κ_A`` of Section
II A of [BuonannoEtAl2012](@citet), and the ``C_{ES^2}`` of [LeviSteinhoff2014b](@citet).
It doesn't have a formula here: the file of the bodies gives it one for each kind of body,
or the approximation replaces it.
"""
@variable κ₁, kappa1
dimension(::typeof(κ₁)) = Dimensionless

"""
    κ₂(binary)
    kappa2(binary)

The constant of the quadrupole that the spin of body 2 induces.  It is defined as
[`κ₁`](@ref) is.
"""
@variable κ₂, kappa2
dimension(::typeof(κ₂)) = Dimensionless

"""
    λ₁(binary)
    lambda1(binary)

The constant of the octupole that the spin of body 1 induces, which is 1 for a black hole.

It is the ``λ`` of Eq. (4.11) of [Marsat2014](@citet), whose numerical factors are arranged
so that ``κ = λ = 1`` for a black hole, and the ``C_{BS^3}`` of
[LeviSteinhoff2014b](@citet).  The LVK doesn't define it.  It is unrelated to the unit
vector [`λ̂`](@ref) and to the tidal deformability [`Λ₁`](@ref).  It doesn't have a formula
here: the file of the bodies gives it one for each kind of body, or the approximation
replaces it.
"""
@variable λ₁, lambda1
dimension(::typeof(λ₁)) = Dimensionless

"""
    λ₂(binary)
    lambda2(binary)

The constant of the octupole that the spin of body 2 induces.  It is defined as
[`λ₁`](@ref) is.
"""
@variable λ₂, lambda2
dimension(::typeof(λ₂)) = Dimensionless

"""
    Λ̃(binary)
    Lambda_tilde(binary)

The combined tidal deformability of the binary,
``\\tilde{Λ} = \\frac{16}{13} \\frac{(M_1 + 12 M_2) M_1^4 Λ_1 +
(M_2 + 12 M_1) M_2^4 Λ_2}{M^5}``, the combination of [`Λ₁`](@ref) and [`Λ₂`](@ref) on
which the leading tidal term of the phase of the waves depends.  It equals `Λ₁` when the
masses are equal and `Λ₁ = Λ₂`.

It is Eq. (19) of [AbacEtAl2025](@cite), which cites [Favata2013](@citet), and Eq. (5) of
[AbbottEtAl2018a](@cite), which cites [WadeEtAl2014](@citet).
[FlanaganHinderer2007](@citet) showed that the tides first enter the phase at relative 5PN
order, and [RaithelEtAl2018](@citet) relate `Λ̃` to the radius of a neutron star.  This form
doesn't depend on the labels of the bodies.  Eqs. (5) and (6) of Wade et al. write it in
`ν` and `√(1 - 4ν)` for ``M_1 > M_2``.  With the signed [`δ`](@ref) in place of
`√(1 - 4ν)`, that form equals the one above for either labeling.  Eq. (5) of Favata has
the opposite sign before the term in `√(1 - 4ν)`, and agrees with the form above only when
body 1 is the lighter.
"""
@variable Λ̃, Lambda_tilde =
    16 / 13 * ((M₁ + 12M₂) * M₁^4 * Λ₁ + (M₂ + 12M₁) * M₂^4 * Λ₂) / M^5
dimension(::typeof(Λ̃)) = Dimensionless
