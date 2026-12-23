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

# The components of the spins in the inertial frame, which a state whose spins precess
# stores.

"""
    χ₁ˣ(binary)
    chi1_x(binary)

The component of the spin of body 1 along the inertial x̂, `χ₁ˣ = χ⃗₁ ⋅ 𝐢`.

A state whose spins precess stores the three components of [`χ⃗₁`](@ref) in place of the
vector, and gives the vector a formula from them.
"""
@variable χ₁ˣ, chi1_x = χ⃗₁ ⋅ 𝐢
dimension(::typeof(χ₁ˣ)) = Dimensionless

"""
    χ₁ʸ(binary)
    chi1_y(binary)

The component of the spin of body 1 along the inertial ŷ, `χ₁ʸ = χ⃗₁ ⋅ 𝐣`, as for
[`χ₁ˣ`](@ref).
"""
@variable χ₁ʸ, chi1_y = χ⃗₁ ⋅ 𝐣
dimension(::typeof(χ₁ʸ)) = Dimensionless

"""
    χ₁ᶻ(binary)
    chi1_z(binary)

The component of the spin of body 1 along the inertial ẑ, `χ₁ᶻ = χ⃗₁ ⋅ 𝐤`, as for
[`χ₁ˣ`](@ref).
"""
@variable χ₁ᶻ, chi1_z = χ⃗₁ ⋅ 𝐤
dimension(::typeof(χ₁ᶻ)) = Dimensionless

"""
    χ₂ˣ(binary)
    chi2_x(binary)

The component of the spin of body 2 along the inertial x̂, `χ₂ˣ = χ⃗₂ ⋅ 𝐢`, as for
[`χ₁ˣ`](@ref).
"""
@variable χ₂ˣ, chi2_x = χ⃗₂ ⋅ 𝐢
dimension(::typeof(χ₂ˣ)) = Dimensionless

"""
    χ₂ʸ(binary)
    chi2_y(binary)

The component of the spin of body 2 along the inertial ŷ, `χ₂ʸ = χ⃗₂ ⋅ 𝐣`, as for
[`χ₁ˣ`](@ref).
"""
@variable χ₂ʸ, chi2_y = χ⃗₂ ⋅ 𝐣
dimension(::typeof(χ₂ʸ)) = Dimensionless

"""
    χ₂ᶻ(binary)
    chi2_z(binary)

The component of the spin of body 2 along the inertial ẑ, `χ₂ᶻ = χ⃗₂ ⋅ 𝐤`, as for
[`χ₁ˣ`](@ref).
"""
@variable χ₂ᶻ, chi2_z = χ⃗₂ ⋅ 𝐤
dimension(::typeof(χ₂ᶻ)) = Dimensionless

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
    χₑ(binary)
    chi_eff(binary)

The effective spin, `χₑ = (M₁ χ₁ˡ + M₂ χ₂ˡ) / M`, which is the mass-weighted component of
the spins along [`ℓ̂`](@ref).

It is Eq. (15) of [AbacEtAl2025](@cite), which cites [Damour2001](@citet),
[Racine2008](@citet), [KesdenEtAl2010](@citet), [SantamariaEtAl2010](@citet), and
[AjithEtAl2009](@citet), and Eq. (3) of [AbbottEtAl2018a](@cite).  The LVK projects the
spins on the direction of the orbital angular momentum, and reports the value at infinite
separation, after evolving the spins back from a reference frequency
([AbacEtAl2025a](@cite), following [GerosaEtAl2015a](@citet)).  This function gives the
instantaneous value described by `binary`, projected on `ℓ̂`.  It doesn't depend on the
labels of the bodies.
"""
@variable χₑ, chi_eff = (M₁ * χ₁ˡ + M₂ * χ₂ˡ) / M
dimension(::typeof(χₑ)) = Dimensionless

"""
    χₚ(binary)
    chi_p(binary)

The effective precession spin, which measures the spin in the orbital plane, `χₚ = max(A₁
M₁² χ₁⊥, A₂ M₂² χ₂⊥) / max(A₁ M₁², A₂ M₂²)`.  Here `χ₁⊥ = |χ⃗₁ × ℓ̂|` is the magnitude of
the component of the spin of body 1 in the orbital plane, `A₁ = 2 + 3M₂/(2M₁)`, and body 2
is treated in the same way.

It is Eqs. (3.3) and (3.4) of [SchmidtEtAl2014](@cite) and Eq. (16) of
[AbacEtAl2025](@cite).  The LVK labels the heavier body 1, and its Eq. (16) is the maximum
above divided by `A₁ M₁²`.  The heavier body has the larger `A M²`, so the denominator above
is the LVK's whichever body is labeled 1, and the value doesn't depend on the labels.  The
LVK takes the components of the spins perpendicular to the orbital angular momentum and
reports the value at infinite separation ([AbacEtAl2025a](@cite)), while this function takes
the instantaneous value described by `binary`.  Its derivatives are undefined wherever the
spins lie along `ℓ̂`, as on every binary with aligned spins, and automatic differentiation
gives `NaN` there.
"""
@variable χₚ, chi_p =
    max(
        M₁ * (4M₁ + 3M₂) * √((χ⃗₁ × ℓ̂) ⋅ (χ⃗₁ × ℓ̂)), M₂ * (4M₂ + 3M₁) * √((χ⃗₂ × ℓ̂) ⋅ (χ⃗₂ × ℓ̂))
    ) / max(M₁ * (4M₁ + 3M₂), M₂ * (4M₂ + 3M₁))
dimension(::typeof(χₚ)) = Dimensionless

"""
    S⃗₁(binary)
    S1(binary)

The spin of body 1, `S⃗₁ = G M₁² χ⃗₁ / c`, which is the angular momentum of the body.

It is the LVK's ``\\vec{S}_1`` (Table 3 of [AbacEtAl2025](@cite)).  Many PN papers, such as
[BoheEtAl2012](@citet), write the same symbol for `c` times the angular momentum, so that a
power of `1/c` is not hidden in a spin, and the page of such a paper defines the spins of
the paper.  The two have the same value, because `c` is 1 in the units of the package, and
differ in their dimensions.
"""
@variable S⃗₁, S1 = G * M₁^2 * χ⃗₁ / c
# An angular momentum is an action per angle.  The formula sets 1 rad = 1, because `χ⃗₁` is
# a pure number.
dimension(::typeof(S⃗₁)) = 𝐌 * 𝐋^2 / (𝐓 * 𝐀)

"""
    S⃗₂(binary)
    S2(binary)

The spin of body 2, `S⃗₂ = G M₂² χ⃗₂ / c`, which is the angular momentum of the body.  It is
defined as [`S⃗₁`](@ref) is.
"""
@variable S⃗₂, S2 = G * M₂^2 * χ⃗₂ / c
dimension(::typeof(S⃗₂)) = 𝐌 * 𝐋^2 / (𝐓 * 𝐀)

"""
    S⃗(binary)
    total_spin(binary)

The total spin, `S⃗ = S⃗₁ + S⃗₂`.
"""
@variable S⃗, total_spin = S⃗₁ + S⃗₂
dimension(::typeof(S⃗)) = 𝐌 * 𝐋^2 / (𝐓 * 𝐀)

"""
    Σ⃗(binary)
    Sigma(binary)

The combination of the spins `Σ⃗ = M (S⃗₂ / M₂ - S⃗₁ / M₁)`.  It has the form of Eq. (3.1)
of [BoheEtAl2012](@cite) and Eq. (3.1) of [MarsatEtAl2013](@cite), whose spins are `c` times
these.

It changes sign when the labels of the bodies are exchanged.
"""
@variable Σ⃗, Sigma = M * (S⃗₂ / M₂ - S⃗₁ / M₁)
dimension(::typeof(Σ⃗)) = 𝐌 * 𝐋^2 / (𝐓 * 𝐀)
