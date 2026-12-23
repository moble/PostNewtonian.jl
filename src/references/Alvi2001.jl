# # Alvi (2001)
#
# [Alvi2001](@Citet) computes the rates at which the mass, the spin, and the horizon area of
# a black hole in a circular binary change at leading order, as energy and angular momentum
# flow into or out of its horizon, for a companion of any mass.  This page transcribes
# three of the paper's results from Sections IV and V of arXiv:gr-qc/0107080v2: the horizon
# integral, the rate at which the companion turns about the hole's spin, and the rates of
# change for an orbit inclined to the hole's equator.

@formulas module Alvi2001

# ## Notation
#
# The paper sets ``G = c = 1`` without saying so, and prints no power of ``1/c``.  The
# module counts the orders of Eq. (21) through a power that it declares on ``\dot{ϕ}``, as
# the section on the rotation of the tidal field explains.
#
# Section II writes ``M_B`` for the mass of the ``B``th hole, BH1 or BH2, and
# ``M = M_1 + M_2`` for the total mass.
import PostNewtonian: M₁, M₂, M

# Section II calls ``b`` the separation of the holes, and defines the orbital angular
# velocity ``Ω_N = (M/b^3)^{1/2}``, the relative velocity ``v = (M/b)^{1/2}``, and the
# Newtonian orbital angular momentum ``\mathbf{L}_N``, whose direction is the package's
# `ℓ̂`.  This ``v`` is defined from the separation, so it agrees with the package's `v`
# only at Newtonian order, which is the order of the paper, and the module uses the
# Newtonian separation ``b = M/v^2`` in place of the package's `r`.  The paper names no
# unit vector along the separation, so the module locates BH2 with the package's `n̂`,
# which points from BH2 to BH1.
import PostNewtonian: v, n̂, ℓ̂ as L̂_N

# Solving the definition of ``v`` for ``b`` gives the separation.
@variable b = M / v^2

# With this ``b``, the orbital angular velocity equals the package's `Ω`.
@variable Ω_N = (M / b^3)^(1/2)

# Section II defines the spin ``\mathbf{S}_B`` of each hole, its magnitude
# ``S_B = (\mathbf{S}_B \cdot \mathbf{S}_B)^{1/2}``, and the parameter ``χ_B`` by
# ``S_B = χ_B M_B^2``, so the spins have the package's normalization, and ``χ_1`` is the
# magnitude of the package's `χ⃗₁`.  A hat marks the unit vector along a vector.  A hole
# without spin has no axis, and Tables I to III take
# ``\hat{\mathbf{L}}_N \cdot \hat{\mathbf{S}}_1 = 1`` when ``χ_1 = 0``.
import PostNewtonian: χ⃗₁, χ⃗₁², χ₁

# The direction of the spin is taken along ``\hat{\mathbf{L}}_N`` for a hole without spin.
@variable Ŝ₁ = χ₁ == 0 ? L̂_N : χ⃗₁/χ₁

# Section II writes ``A_B`` for the area of each hole's horizon, and defines its radius
# ``r_{HB} = M_B[1 + (1 - χ_B^2)^{1/2}]``, its angular velocity
# ``Ω_{HB} = χ_B (2r_{HB})^{-1}``, and its surface gravity
# ``κ_B = (1 - χ_B^2)^{1/2} (2r_{HB})^{-1}``.  The module defines all three for BH1.
@variable rₕ₁ = M₁ * (1 + (1 - χ⃗₁²)^(1/2))

# The angular velocity of the horizon is ``Ω_{H1}``.
@variable Ωₕ₁ = χ₁ * (2rₕ₁)^(-1)

# The vocabulary's `κ₁` is the constant of the spin-induced quadrupole, so the module
# defines the surface gravity.
@variable κ₁ = (1 - χ⃗₁²)^(1/2) * (2rₕ₁)^(-1)

# Section IV uses Boyer–Lindquist coordinates ``(t, r, θ, ϕ)`` centered on BH1, with
# ``\mathbf{S}_1`` along ``θ = 0``.  Below Eq. (8) the paper calls the polar angle of BH2 in
# these coordinates ``θ_0``, and Section V writes ``θ(t)`` for the same angle as BH2 moves.
# BH2 lies in the direction ``-\hat{\mathbf{n}}`` from BH1, so
# ``\sin θ = |\hat{\mathbf{S}}_1 \times \hat{\mathbf{n}}|``.  The module squares this, and
# not the cosine, because ``1 - \cos^2 θ`` is only rounding error when the spin lies within
# about ``10^{-8}`` radians of the line between the holes.
@variable sin²θ = (Ŝ₁ × n̂) ⋅ (Ŝ₁ × n̂)

# ## Domain
#
# Eqs. (19) and (21) hold for circular orbits of black holes, with the orbital plane
# inclined by no more than about 20° to the equator of each hole, so that each spin lies
# within about 20° of ``\hat{\mathbf{L}}_N`` or of its opposite (Section V B).  Section V B
# also requires that the tidal field, as seen from the horizon, rotate mainly in the
# direction of ``ϕ``, that is, ``|\dot{θ}| \ll |\dot{ϕ} - Ω_{H1}|``, and Section II assumes
# ``χ_B \leq 0.998``.  No predicate states these conditions, so the domain admits spins in
# any direction.  The rates of one hole hold for a companion of any kind (Section I), but
# those of BH2 are found by exchanging the bodies, so the domain requires two black holes.
#
# The paper works at Newtonian order and names neither coordinates nor spin variables, so
# the domain names neither.
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isbinaryblackhole(binary)

# ## The horizon integral
#
# Eqs. (9) give the rates of change of the spin, the mass, and the area of BH1 when the
# tidal field of BH2 rotates rigidly about ``\mathbf{S}_1`` at the rate ``Ω``, in terms of
# an integral ``I`` over the horizon.  Section IV A approximates ``I`` by ``I_0``, its
# value for a companion at rest, and [Eq. (10)](@id Alvi2001.Eq_10) gives ``I_0``:
# ```math
# I_0(θ_0) = \frac{16 r_{H1}}{5 b^6} M_1^5 M_2^2 \sin^2 θ_0
#   \left(1 - \frac{3}{4} χ_1^2 + \frac{15}{4} χ_1^2 \sin^2 θ_0\right) .
# ```
# Eq. (21) evaluates it at the present angle ``θ(t)``, so the code writes ``θ`` for
# ``θ_0``.
@variable eq="10" I₀ =
    16rₕ₁ / (5b^6) * M₁^5 * M₂^2 * sin²θ * (1 - 3/4 * χ⃗₁² + 15/4 * χ⃗₁² * sin²θ)

# ## The rotation of the tidal field
#
# Section V B describes the motion of BH2, as seen from BH1, by its polar angle ``θ(t)``
# and its azimuth ``ϕ(t)``, and the rate ``\dot{ϕ}`` takes the place of the rate ``Ω`` of
# Eqs. (9).  Section IV A notes that ``M_1 Ω`` is of order ``v^3``.  By the definitions of
# Section II, ``M_1 Ω_{H1} = χ_1/(2[1 + (1 - χ_1^2)^{1/2}])``, which is of order one
# unless the hole spins slowly.  With ``G`` and ``c`` restored, ``Ω_N`` contains no ``c``,
# while ``Ω_{H1}`` is proportional to ``c^3``, so ``\dot{ϕ}``, which is of the order of
# ``Ω_N``, is three powers of ``1/c`` beyond ``Ω_{H1}``.  The text below Eq. (12) agrees:
# absorption by a rotating hole is 2.5PN orders below the quadrupole flux, and absorption
# by a hole without spin, which comes from ``\dot{ϕ}`` alone, is 4PN orders below it.  The
# module declares that power on ``\dot{ϕ}``, so that each bracket of Eq. (21) is counted
# as a series.
#
# For an orbit whose normal ``\hat{\mathbf{L}}_N`` is inclined to ``\mathbf{S}_1``,
# [Eqs. (19)](@id Alvi2001.Eq_19) give ``θ`` and the rate at which ``ϕ`` changes,
# expressions that the paper calls meaningful only in averages over an orbit:
# ```math
# \sin^2 θ(t) = 1 - \left(1
#   - \left[\hat{\mathbf{L}}_N(t) \cdot \hat{\mathbf{S}}_1(t)\right]^2\right)
#   \sin^2 Ω_N t , \qquad
# \dot{ϕ}(t) = \frac{Ω_N \hat{\mathbf{L}}_N(t) \cdot \hat{\mathbf{S}}_1(t)}{\sin^2 θ(t)} .
# ```
# The first gives ``θ`` through the time ``t`` since BH2 crossed the equatorial plane of
# BH1 (Section V A), which the package does not record, so the code takes ``\sin^2 θ`` from
# its definition in the Notation.
@variable eq="19" ϕ̇::PNExpansionVariable{3} = Ω_N * (L̂_N ⋅ Ŝ₁) / sin²θ

# ## The rates of change
#
# [Eq. (21)](@id Alvi2001.Eq_21) applies Eqs. (9) at each instant, with ``θ(t)`` and
# ``\dot{ϕ}(t)`` from Eqs. (19) and ``I_0`` from Eq. (10).  Section IV A writes an overdot
# for ``d/dt``.  The first of the three relations gives the rate of change of the magnitude
# ``S_1`` of the spin:
# ```math
# \frac{dS_1}{dt} = \left[\dot{ϕ}(t) - Ω_{H1}\right] I_0[θ(t)] .
# ```
# The paper does not give the change in the direction of the spin that absorption causes.
@pn_expression Ṡ₁ = @pn_expansion(ϕ̇ - Ωₕ₁) * I₀

# The second gives the rate of change of the mass:
# ```math
# \frac{dM_1}{dt} = \dot{ϕ}(t) \left[\dot{ϕ}(t) - Ω_{H1}\right] I_0[θ(t)] .
# ```
@pn_expression Ṁ₁ = ϕ̇ * @pn_expansion(ϕ̇ - Ωₕ₁) * I₀

# The third gives the rate of change of the area,
# ```math
# \frac{κ_1}{8π} \frac{dA_1}{dt} = \left[\dot{ϕ}(t) - Ω_{H1}\right]^2 I_0[θ(t)] ,
# ```
# which, solved for ``dA_1/dt`` as Eq. (11) writes it for aligned spins, is
# ```math
# \frac{dA_1}{dt} = 8π κ_1^{-1} \left[\dot{ϕ}(t) - Ω_{H1}\right]^2 I_0[θ(t)] .
# ```
@pn_expression Ȧ₁ = 8π * κ₁^(-1) * @pn_expansion((ϕ̇ - Ωₕ₁)^2) * I₀

# Section II obtains the formulas for BH2 by exchanging the subscripts
# ``1 \leftrightarrow 2``.  For the spin, that gives
# ```math
# \dot{S}_2 = \dot{S}_1 \big|_{1 \leftrightarrow 2} .
# ```
@pn_expression Ṡ₂ = @pn_expansion(Ṡ₁(swapped(binary)))

# For the mass, it gives
# ```math
# \dot{M}_2 = \dot{M}_1 \big|_{1 \leftrightarrow 2} .
# ```
@pn_expression Ṁ₂ = @pn_expansion(Ṁ₁(swapped(binary)))

# For the area, it gives
# ```math
# \dot{A}_2 = \dot{A}_1 \big|_{1 \leftrightarrow 2} .
# ```
@pn_expression Ȧ₂ = @pn_expansion(Ȧ₁(swapped(binary)))

#-
end # module Alvi2001

@testitem "Alvi (2001) upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of the module on binaries inside its
    # domain, in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  It also requires every
    # formula to refuse the binaries outside the domain.
    # The domain admits two black holes on an orbit without eccentricity, with spins in any
    # direction, and doesn't require a particular convention, so precessing binaries and
    # samples in ADM coordinates or with the canonical spins are inside.  An eccentric
    # binary of two black holes, a binary with a neutron star, and a binary that doesn't
    # store its bodies are outside.  The spins of `precessing` lie about 49° and 112° from
    # `ℓ̂`, beyond the 20° within which the paper's Eqs. (19) and (21) hold, a limit that a
    # domain can't state.  Every sample has a spin on each body, so the branch of `Ŝ₁` for a
    # body without spin isn't evaluated.
    using PostNewtonian: check_reference, Alvi2001
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, with_star
    using .ReferenceSamples: without_bodies, eccentric_black_holes, harmonic, adm, canonical

    @test isempty(
        check_reference(
            Alvi2001,
            aligned_spins => harmonic,
            equal_masses => harmonic,
            precessing => harmonic,
            aligned_spins => adm,
            aligned_spins => canonical;
            outside=(
                without_bodies => harmonic,
                with_star => harmonic,
                eccentric_black_holes => harmonic,
            ),
        ),
    )
end
