# The estimate of the time to merger and the frequency of the innermost stable circular
# orbit (ISCO).
#
# The frequency of the ISCO is defined in the module of the paper that gives it, and is
# given its name in the package here.  The time to merger is the package's own estimate, at
# the lowest post-Newtonian order.

import PostNewtonian: HannaEtAl2008, 𝐀, 𝐓

"""
    Ω_ISCO(binary)
    Omega_ISCO(binary)

Half the frequency of the (2,2) mode at the innermost stable circular orbit (ISCO), from
the fit of [HannaEtAl2008](@citet) to the ISCO of the final black hole, `Ω_ISCO = π f_ISCO`,
where `f_ISCO` is the frequency of the waves.

The fit is for bodies without spins: the spins change the spin of the final black hole, and
with it the whole frequency, so a spinning binary raises
[`IncompatibleBinary`](@ref PostNewtonian.IncompatibleBinary).  Whether a binary is
spinning is decided by the type of its state, and every state type that the package has so
far can hold spins, so `Ω_ISCO` raises that error for every binary that the package can
make, even one whose spins are zero.  The frequency of the waves is `Ω_ISCO / π`.
"""
@variable Ω_ISCO, Omega_ISCO = HannaEtAl2008.Ω_ISCO
dimension(::typeof(Ω_ISCO)) = 𝐀 / 𝐓

"""
    τ(binary, approximation)
    estimated_time_to_merger(binary, approximation)

The package's estimate of the time to merger, at the lowest post-Newtonian order.

At that order the binding energy and the flux are powers of `v`, `ℰ₀ = A v²` and
`ℱ₀ = B v¹⁰`, and the time to merger is the integral of `-dℰ / ℱ` from `v` to infinity:
```math
τ = \\int_v^\\infty \\frac{-2 A v'}{B v'^{10}} \\, dv' = -\\frac{A v^2}{4 B v^{10}}
  = -\\frac{ℰ_0}{4 ℱ_0} = \\frac{5 G M}{256 ν v^8 c^3} ,
```
which is the result of [Peters1964](@citet).  The formula is written from the first terms
of [`ℰ`](@ref) and [`ℱ`](@ref), so it doesn't hold any coefficient of a paper.
"""
@pn_expression τ, estimated_time_to_merger =
    -@pn_expansion(terms(ℰ, 0, 0)) / (4 * @pn_expansion(terms(ℱ, 0, 0)))
dimension(::typeof(τ)) = 𝐓
