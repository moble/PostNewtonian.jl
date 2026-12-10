# Notation that several papers share and the package itself does not use.  It is neither
# public nor brought into `PostNewtonian`, so a paper imports it from this module under the
# paper's own spelling, as in `import PostNewtonian.PNVariables: Sˡ as Sₗ`.

"""
    Sⁿ(binary)

The component of the total spin along the separation, `Sⁿ = S⃗ ⋅ n̂`.
"""
@variable Sⁿ = S⃗ ⋅ n̂

"""
    Sˡ(binary)

The component of the total spin along the orbital angular velocity, `Sˡ = S⃗ ⋅ ℓ̂`.
"""
@variable Sˡ = S⃗ ⋅ ℓ̂

"""
    Σⁿ(binary)

The component of [`Σ⃗`](@ref) along the separation, `Σⁿ = Σ⃗ ⋅ n̂`.
"""
@variable Σⁿ = Σ⃗ ⋅ n̂

"""
    Σˡ(binary)

The component of [`Σ⃗`](@ref) along the orbital angular velocity, `Σˡ = Σ⃗ ⋅ ℓ̂`.
"""
@variable Σˡ = Σ⃗ ⋅ ℓ̂
