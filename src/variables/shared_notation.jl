# Notation that several papers share and the package itself does not use.  It is neither
# public nor brought into `PostNewtonian`, so a paper imports it from this module under the
# paper's own spelling, as in `import PostNewtonian.PNVariables: Sˡ as Sₗ`.

"""
    Sⁿ(binary)

The component of the total spin along the separation, `Sⁿ = S⃗ ⋅ n̂`.
"""
@variable Sⁿ = S⃗ ⋅ n̂
dimension(::typeof(Sⁿ)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    Sˡ(binary)

The component of the total spin along the orbital angular velocity, `Sˡ = S⃗ ⋅ ℓ̂`.
"""
@variable Sˡ = S⃗ ⋅ ℓ̂
dimension(::typeof(Sˡ)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    Sλ(binary)

The component of the total spin along the direction in which the separation turns,
`Sλ = S⃗ ⋅ λ̂`.
"""
@variable Sλ = S⃗ ⋅ λ̂
dimension(::typeof(Sλ)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    Σⁿ(binary)

The component of [`Σ⃗`](@ref) along the separation, `Σⁿ = Σ⃗ ⋅ n̂`.
"""
@variable Σⁿ = Σ⃗ ⋅ n̂
dimension(::typeof(Σⁿ)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    Σˡ(binary)

The component of [`Σ⃗`](@ref) along the orbital angular velocity, `Σˡ = Σ⃗ ⋅ ℓ̂`.
"""
@variable Σˡ = Σ⃗ ⋅ ℓ̂
dimension(::typeof(Σˡ)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    Σλ(binary)

The component of [`Σ⃗`](@ref) along the direction in which the separation turns,
`Σλ = Σ⃗ ⋅ λ̂`.
"""
@variable Σλ = Σ⃗ ⋅ λ̂
dimension(::typeof(Σλ)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)
