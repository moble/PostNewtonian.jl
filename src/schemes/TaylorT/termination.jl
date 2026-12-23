# When a TaylorT evolution must stop, beyond what the binary itself requires: `v̇` must stay
# positive.

"""
    termination(binary, tangent, scheme::TaylorT)

The [`validity`](@ref) of `binary` and the rate of change of [`v`](@ref) in `tangent`,
named `v̇`, each of which is positive while the evolution may continue.

The rate `v̇` is positive while the binary inspirals, but it may change sign at large `v`.
Under [`TaylorT1`](@ref), it does so where the value of `ℱ + Ṁ₁ + Ṁ₂` or that of
[`ℰ′`](@ref) does.  Under [`TaylorT4`](@ref) and [`TaylorT5`](@ref), it does so where the
one series that is truncated does: that of the ratio `-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′`, or that of its
reciprocal.
"""
function termination(binary, tangent, scheme::TaylorT)
    # The tangent has the layout of the state, so `v` reads the rate of `v` from it.
    return (; validity(binary)..., v̇=v(tangent))
end
