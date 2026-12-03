# Fill an array with radiated mode weights of one family at one instant, in the co-orbital
# frame.

"""
    mode_weights!(w, family, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)

Fill `w` with the modes of one family of `binary` at one instant, in the co-orbital frame.

The mode weights are the coefficients of the modes, which are the values of the members of
the family, such as `h[ℓ, m]`, for every `(ℓ, m)` from `ℓₘᵢₙ` through `ℓₘₐₓ`.
"""
function mode_weights! end

"""
    h!(w, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)

Fill `w` with the modes of the strain: [`mode_weights!`](@ref) for the family `h`.
"""
function h! end

"""
    Ψ_M!(w, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)

Fill `w` with the modes of the Moreschi supermomentum: [`mode_weights!`](@ref) for the
family `Ψ_M`.
"""
function Ψ_M! end
