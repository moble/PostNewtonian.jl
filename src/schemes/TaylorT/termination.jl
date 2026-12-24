# When a TaylorT evolution must stop, beyond what the binary itself requires: `v̇` must stay
# positive.

"""
    termination(binary, tangent, scheme::TaylorT)

The [`validity`](@ref) of `binary` and the rate of change of [`v`](@ref) in `tangent`,
named `v̇`, each of which is positive while the evolution may continue.

The rate `v̇ = -(ℱ + Ṁ₁ + Ṁ₂) / ℰ′` is positive while the binary inspirals.  It changes sign
where the sum of the series of [`ℱ`](@ref), [`Ṁ₁`](@ref), and [`Ṁ₂`](@ref) does, or that of
[`ℰ′`](@ref), either of which may happen at large `v`.
"""
function termination(binary, tangent, scheme::TaylorT)
    # The tangent has the layout of the state, so `v` reads the rate of `v` from it.
    return (; validity(binary)..., v̇=v(tangent))
end
