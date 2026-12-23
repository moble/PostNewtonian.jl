# The spins and their combinations.

"""
    χ⃗₁(binary)
    chi1(binary)

The dimensionless spin of body 1, as a `QuatVec` of Quaternionic.

It is ``c \\vec{J}_1 / (G M_1^2)``, where ``\\vec{J}_1`` is the angular momentum of the
body, and its magnitude is the LVK's ``χ_1`` (Table 3 of [AbacEtAl2025](@cite)).  Which
vector of the body is meant, such as the one of conserved norm under the covariant
condition, is a convention of the approximation; see [`spin_variables`](@ref).  It does not
have a formula here: a state stores it, or a formula for it is given in the file of the
state.
"""
@variable χ⃗₁, chi1
dimension(::typeof(χ⃗₁)) = Dimensionless

"""
    χ⃗₂(binary)
    chi2(binary)

The dimensionless spin of body 2, as a `QuatVec` of Quaternionic.  It is defined as
[`χ⃗₁`](@ref) is.
"""
@variable χ⃗₂, chi2
dimension(::typeof(χ⃗₂)) = Dimensionless

"""
    χ₁ˡ(binary)
    chi1_ell(binary)

The component of the spin of body 1 along the orbital angular velocity, `χ₁ˡ = χ⃗₁ ⋅ ℓ̂`.

A state whose spins stay along [`ℓ̂`](@ref) may store it in place of [`χ⃗₁`](@ref).
"""
@variable χ₁ˡ, chi1_ell = χ⃗₁ ⋅ ℓ̂
dimension(::typeof(χ₁ˡ)) = Dimensionless

"""
    χ₂ˡ(binary)
    chi2_ell(binary)

The component of the spin of body 2 along the orbital angular velocity, `χ₂ˡ = χ⃗₂ ⋅ ℓ̂`.

A state whose spins stay along [`ℓ̂`](@ref) may store it in place of [`χ⃗₂`](@ref).
"""
@variable χ₂ˡ, chi2_ell = χ⃗₂ ⋅ ℓ̂
dimension(::typeof(χ₂ˡ)) = Dimensionless

"""
    χ₁(binary)
    chi1_magnitude(binary)

The magnitude of the dimensionless spin of body 1, `χ₁ = √(χ⃗₁ ⋅ χ⃗₁)`, which is ``c
|\\vec{J}_1| / (G M_1^2)`` and lies between 0 and 1 for a black hole.  It is the LVK's
``χ_1`` (Table 3 of [AbacEtAl2025](@cite)).

Its derivative with respect to the components of [`χ⃗₁`](@ref) is undefined at zero spin,
where automatic differentiation gives `NaN`, so where only the square is needed,
[`χ⃗₁²`](@ref) is the better choice.
"""
@variable χ₁, chi1_magnitude = √(χ⃗₁ ⋅ χ⃗₁)
dimension(::typeof(χ₁)) = Dimensionless

"""
    χ₂(binary)
    chi2_magnitude(binary)

The magnitude of the dimensionless spin of body 2, `χ₂ = √(χ⃗₂ ⋅ χ⃗₂)`.  It is defined as
[`χ₁`](@ref) is.
"""
@variable χ₂, chi2_magnitude = √(χ⃗₂ ⋅ χ⃗₂)
dimension(::typeof(χ₂)) = Dimensionless

"""
    χ⃗₁²(binary)
    chi1_squared(binary)

The square of the dimensionless spin of body 1, `χ⃗₁² = χ⃗₁ ⋅ χ⃗₁`.

Its derivatives are defined for every spin, and are zero at zero spin, where those of the
magnitude [`χ₁`](@ref) are undefined.
"""
@variable χ⃗₁², chi1_squared = χ⃗₁ ⋅ χ⃗₁
dimension(::typeof(χ⃗₁²)) = Dimensionless

"""
    χ⃗₂²(binary)
    chi2_squared(binary)

The square of the dimensionless spin of body 2, `χ⃗₂² = χ⃗₂ ⋅ χ⃗₂`.  It is defined as
[`χ⃗₁²`](@ref) is.
"""
@variable χ⃗₂², chi2_squared = χ⃗₂ ⋅ χ⃗₂
dimension(::typeof(χ⃗₂²)) = Dimensionless

"""
    S⃗₁(binary)
    S1(binary)

The spin of body 1, `S⃗₁ = G M₁² χ⃗₁`, which is `c` times the angular momentum of the body.

This is the spin of [BoheEtAl2012](@cite) and of the papers that follow it, in which a power
of `1/c` is not hidden in a spin.  The LVK's ``\\vec{S}_1`` is the angular momentum, which
is `S⃗₁ / c` (Table 3 of [AbacEtAl2025](@cite)).
"""
@variable S⃗₁, S1 = G * M₁^2 * χ⃗₁
# `c` times an angular momentum, which is an action per angle.  The formula sets 1 rad = 1,
# because `χ⃗₁` is a pure number.
dimension(::typeof(S⃗₁)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    S⃗₂(binary)
    S2(binary)

The spin of body 2, `S⃗₂ = G M₂² χ⃗₂`, which is `c` times the angular momentum of the body,
as for [`S⃗₁`](@ref).
"""
@variable S⃗₂, S2 = G * M₂^2 * χ⃗₂
dimension(::typeof(S⃗₂)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    S⃗(binary)
    total_spin(binary)

The total spin, `S⃗ = S⃗₁ + S⃗₂`, as in Eq. (3.1) of [BoheEtAl2012](@cite).
"""
@variable S⃗, total_spin = S⃗₁ + S⃗₂
dimension(::typeof(S⃗)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)

"""
    Σ⃗(binary)
    Sigma(binary)

The combination of the spins `Σ⃗ = M (S⃗₂ / M₂ - S⃗₁ / M₁)`, as in Eq. (3.1) of
[BoheEtAl2012](@cite) and Eq. (3.1) of [MarsatEtAl2013](@cite).

It changes sign when the labels of the bodies are exchanged.
"""
@variable Σ⃗, Sigma = M * (S⃗₂ / M₂ - S⃗₁ / M₁)
dimension(::typeof(Σ⃗)) = 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀)
