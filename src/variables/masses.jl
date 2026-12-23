# The masses and their various combinations.

"""
    M₁(binary)
    M1(binary)

The mass of body 1.

The LVK labels the heavier body 1, in Table 3 of [AbacEtAl2025](@cite).  That ordering is
recommended here but not required, because an ordering that holds at one time need not hold
at all times; in numerical relativity, for example, junk radiation changes the two masses
by different amounts.  The orbital phase is measured to body 1, so the modes with odd `m`
change sign when the labels are exchanged.
"""
@variable M₁, M1
dimension(::typeof(M₁)) = 𝐌

"""
    M₂(binary)
    M2(binary)

The mass of body 2.  The labels of the bodies are discussed under [`M₁`](@ref).
"""
@variable M₂, M2
dimension(::typeof(M₂)) = 𝐌

"""
    M(binary)
    total_mass(binary)

The total mass, `M = M₁ + M₂`.

The LVK's definition is the same; see the text after Eq. (10) and Table 3 of
[AbacEtAl2025](@cite), and the papers cited there,
[PetersMathews1963, Thorne1987, FinnChernoff1993, WillWiseman1996](@cite).
"""
@variable M, total_mass = M₁ + M₂
dimension(::typeof(M)) = 𝐌

"""
    μ(binary)
    reduced_mass(binary)

The reduced mass, `μ = M₁ M₂ / M`.

The LVK writes it as `Mη`; see the text after Eq. (10) and Table 3 of
[AbacEtAl2025](@cite), and the papers cited there,
[PetersMathews1963, Thorne1987, FinnChernoff1993, WillWiseman1996](@cite).
"""
@variable μ, reduced_mass = M₁ * M₂ / M
dimension(::typeof(μ)) = 𝐌

"""
    ν(binary)
    reduced_mass_ratio(binary)

The reduced mass ratio, `ν = μ / M = M₁ M₂ / M²`, which is at most 1/4.

Many papers call it the symmetric mass ratio.  The LVK writes it as `η`; see the text after
Eq. (10) and Table 3 of [AbacEtAl2025](@cite), and the papers cited there,
[PetersMathews1963, Thorne1987, FinnChernoff1993, WillWiseman1996](@cite).
"""
@variable ν, reduced_mass_ratio = μ / M
dimension(::typeof(ν)) = Dimensionless

"""
    δ(binary)
    mass_difference_ratio(binary)

The difference of the masses relative to the total mass, `δ = (M₁ - M₂) / M`.

It is negative when body 2 is the heavier, because the labels of the bodies are not ordered;
see [`M₁`](@ref).  A formula that its paper prints with `√(1 - 4ν)` for `M₁ ≥ M₂` is written
with `δ`, which equals that root when body 1 is the heavier.
"""
@variable δ, mass_difference_ratio = (M₁ - M₂) / M
dimension(::typeof(δ)) = Dimensionless

"""
    ℳ(binary)
    chirp_mass(binary)

The chirp mass, `ℳ = (M₁ M₂)^(3/5) / M^(1/5)`, which is `ν^(3/5) M`.

At the Newtonian order, it is the one combination of the masses on which both the amplitude
of the waves at a given frequency and the rate of change of that frequency depend, as in
Eq. (13) of [AbacEtAl2025](@cite), which cites [CutlerEtAl1992](@citet) and
[FinnChernoff1993](@citet), and Eq. (2) of [AbbottEtAl2018a](@cite).  It doesn't depend on
the labels of the bodies.
"""
@variable ℳ, chirp_mass = (M₁ * M₂)^(3 / 5) / M^(1 / 5)
dimension(::typeof(ℳ)) = 𝐌
