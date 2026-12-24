md"""
# The Newtonian chirp

!!! info "Summary"
    At Newtonian order, the frequency parameter `v` and the phase `Φ` of a binary on a
    quasicircular orbit follow closed forms in time, which are called the Newtonian chirp.
    On this page, an evolution under [`TaylorT1`](@ref PostNewtonian.TaylorT1) at that
    order, both forward and backward in time, is compared with the closed forms at each of
    its steps, and the two agree to within a bound that is derived from the tolerances of
    the solver.

A binary on a quasicircular orbit loses energy to gravitational waves, so its orbit shrinks
and its frequency rises, which is called a chirp.  The rate at which the frequency rises
follows from the balance equation ``d\mathcal{E}/dt = -\mathcal{F}``, in which
``\mathcal{E}`` is the binding energy of the binary and ``\mathcal{F}`` is the flux of
energy in the waves.  The result of integrating that equation in time is in Eqs. (484)–(486)
of [Blanchet2024](@citet), which are, with ``G = c = 1``,
```math
τ = \frac{ν}{5M} (t_0 - t) , \qquad
x = \frac{τ^{-1/4}}{4} \bigl\{ 1 + \cdots \bigr\} , \qquad
ψ = ψ_0 - \frac{x^{-5/2}}{32ν} \bigl\{ 1 + \cdots \bigr\} .
```
Here ``M`` is the total mass, ``ν`` is the symmetric mass ratio, and ``t_0`` and ``ψ_0``
are constants of integration.  The frequency ``Ω`` is half the frequency of the (2,2) mode,
``x = (MΩ)^{2/3}``, and ``ψ`` is the phase whose rate of change is ``Ω``.  The terms that
follow the 1 in each pair of braces are of higher post-Newtonian (PN) order, and without
them these equations are the Newtonian chirp.

In the package, [`v`](@ref PostNewtonian.v) is ``\sqrt{x}`` and [`Φ`](@ref PostNewtonian.Φ)
is ``ψ``, as is documented in their docstrings, so the equation for ``x`` becomes
``v^{-8} = 256 τ``.  At the start of the evolution, at ``t = 0``, the binary has
``v = v_0`` and ``Φ = Φ_0``.  Subtracting the equations there from the same equations at
the time ``t``, which may be before or after the start, removes the constants of
integration and leaves the two closed forms that are tested here:
```math
v^{-8} + \frac{256}{5} \frac{ν t}{M} = v_0^{-8} , \qquad
Φ + \frac{v^{-5}}{32ν} = Φ_0 + \frac{v_0^{-5}}{32ν} .
```
Each is written with a constant on its right side, for a reason that is given below with
the tolerances.  At Newtonian order, TaylorT1 solves the same balance equation numerically,
with the Newtonian terms of ``\mathcal{E}`` and ``\mathcal{F}`` alone, and advances `Φ` at
the rate `Ω`, so its evolution has to satisfy both closed forms.

## The evolution

The binary is made of two black holes without spins, of masses 0.6 and 0.4, so that
``M = 1`` and ``ν = 0.24``, and it starts at ``v_0 = 1/5`` and ``Φ_0 = 0``.  The six
numbers of its state, a [`Quasicircular`](@ref PostNewtonian.Quasicircular), are the two
masses, the components of the two spins along the orbital axis, `v`, and `Φ`.  It is evolved
under TaylorT1 at the PN order 0, forward in time until `v` has doubled and backward in time
until `Ω` has halved.  Because ``Ω = v^3 / M``, the evolution forward ends where `Ω` reaches
eight times its initial value.  The steps in both directions are in one trajectory, in the
order of time, with the start of the evolution somewhere in the middle.
"""

using TestItems: @testitem  #hide
@testitem "A TaylorT1 evolution at Newtonian order follows the chirp" begin  #hide
using PostNewtonian: v, Φ, ν, M, Ω, times, terminated_by
v₀, Φ₀ = 1 / 5, 0.0
binary = BBH(Quasicircular(0.6, 0.4, 0.0, 0.0, v₀, Φ₀))
scheme = TaylorT1(PNApproximation(0))
trajectory = orbital_evolution(binary, scheme; Ωₑ=Ω(binary) / 2, Ωₗ=8Ω(binary))
#+

# Each direction ends because it reaches the frequency given for it, and not for another
# reason, so the comparisons below cover every `v` from ``2^{-1/3} / 5``, which is about
# 0.16, to 2/5.
@test terminated_by(trajectory) == (backward=:Ωₑ, forward=:Ωₗ)
#+

# ## The tolerance
#
# The solver takes `N` steps in the two directions together, and it estimates the error made
# in each.  It accepts a step only when the root mean square, over the six numbers of the
# state, of the estimated error of each number divided by the tolerance of that number is at
# most 1.  The masses and the spins do not change, so their errors are zero, and the
# estimated error of `v` or `Φ` is at most ``\sqrt{6}`` times its tolerance.  By default, as
# is documented in the docstring of
# [`orbital_evolution`](@ref PostNewtonian.orbital_evolution), the tolerance of a number
# ``u`` without a unit, such as `v` or `Φ`, is ``ϵ (1 + |u|)``, where ``ϵ`` is the machine
# epsilon to the power 11/16.  So the error of `v` in one step is at most
# ``\sqrt{6} ϵ (1 + v)``.  The smallest `v` is ``v_1``, at the earliest step, so that error
# is at most the fraction ``η = \sqrt{6} ϵ (1 + v_1) / v_1`` of `v`.  The estimate is the
# difference between the solution of order 9 that the solver keeps and a solution of order
# 8, so the error of the kept solution is far smaller than its estimate, and the bounds
# below are generous.
ϵ = eps()^(11 / 16)
v₁ = v(trajectory[1])
η = √6 * ϵ * (1 + v₁) / v₁
N = length(trajectory) - 1
#+

# ## The frequency parameter
#
# Along the chirp, the left side of the first closed form stays equal to ``v_0^{-8}``.  An
# error ``δv`` in one step changes it by ``-8 v^{-9} δv``, which is at most
# ``8 η v^{-8} ≤ 8 η v_1^{-8}`` in size.  The left side is constant along every solution of
# the balance equation at this order, wherever it starts, so the change stays as it is
# through the steps that follow, in either direction, and after at most `N` steps the two
# sides differ by at most ``8 N η v_1^{-8}``.  This is why the closed form is written with a
# constant on its right side: the error of `v` itself grows as the chirp speeds up, but the
# error of the left side does not.
for (t, b) ∈ zip(times(trajectory), trajectory)
    @test v(b)^-8 + 256 / 5 * ν(b) * t / M(b) ≈ v₀^-8 atol = 8N * η * v₁^-8
end
#+

# ## The phase
#
# Errors ``δΦ`` and ``δv`` in one step change the left side of the second closed form by
# ``δΦ - 5 v^{-6} δv / (32ν)``, and that left side is also constant along every solution.
# The part of the change from ``δv`` is at most ``5 η v^{-5} / (32ν) ≤ 5 η J_1`` in size,
# where ``J_1 = v_1^{-5} / (32ν)``.  The part from ``δΦ`` is at most
# ``\sqrt{6} ϵ (1 + |Φ|)``.  With ``Φ_0 = 0``, the closed form keeps ``|Φ|`` below ``J_1``,
# which is larger than 1, so that part is at most ``2 \sqrt{6} ϵ J_1``, which is less than
# ``η J_1``.  After at most `N` steps the two sides differ by at most ``6 N η J_1``.
for b ∈ trajectory
    @test Φ(b) + v(b)^-5 / (32ν(b)) ≈ Φ₀ + v₀^-5 / (32ν(b)) atol = 6N * η * v₁^-5 / (32ν(b))
end
#+

# ## What the test can detect
#
# The solver takes about 30 steps in each direction, so, relative to the right sides of the
# closed forms, the two bounds are about ``9 × 10^{-7}`` and ``3 × 10^{-7}``, while the
# largest differences found are about ``3 × 10^{-12}`` and ``2 × 10^{-13}``.  An error that
# is smaller than the bounds, in the evolution or in the closed forms, would not be
# detected.  An error in a coefficient of the Newtonian energy or flux, or in a power of `v`
# in either, would change the rate of `v`, and the left side of the first closed form would
# drift away from ``v_0^{-8}``.  A change of the rate by a fraction ``δ`` makes it drift by
# nearly ``δ v_0^{-8}`` by the end of the evolution forward, where ``v^{-8}`` has fallen to
# ``v_0^{-8} / 256``, and by about ``5 δ v_0^{-8}`` by the end of the evolution backward,
# where ``v^{-8}`` has risen to about ``6 v_0^{-8}``.  So such an error is detected if
# ``δ`` is larger than about ``2 × 10^{-7}``.  A rate with the wrong sign in one direction,
# which is an error of order one, would be detected in the same way.
#
# At higher orders, Eqs. (485) and (486) are truncated series, which a TaylorT1 evolution
# does not follow exactly, so the claim of this page is made only at Newtonian order.

end  #hide
