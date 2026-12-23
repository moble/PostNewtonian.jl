# A binary made from keywords, as in `BBH(; M₁, M₂, χ⃗₁, χ⃗₂, Ω)`.
#
# The state type is chosen from the names of the keywords by one method of `BinaryState`,
# and `BBH`, `BHNS`, and `NSNS` call it and add their bodies.

"""
    BinaryState(; M₁, M₂, χ⃗₁, χ⃗₂, χ₁ˡ, χ₂ˡ, R, v, Ω, Φ=0)

The state of a binary, of the type that the keywords call for.

Spins given as vectors, `χ⃗₁` and `χ⃗₂`, or a rotor `R`, make a
[`Quasispherical`](@ref PostNewtonian.Quasispherical) state, and spins given by their
components along `ℓ̂`, `χ₁ˡ` and `χ₂ˡ`, or not at all, make a [`Quasicircular`](@ref) state;
a spin that is not given is zero.  Exactly one of `v` and the frequency `Ω` is given, and
`Ω` is converted to `v` by inverting `Ω = c³ v³ / (G M)`.  Each keyword is accepted in
either spelling, as in `BinaryState(; M1=0.6, M2=0.4, Omega=0.01)`, and the numbers are
converted as the keyword constructor of the state converts them.  Mixing the two kinds of
spin, or giving both or neither of `v` and `Ω`, raises an `ArgumentError`.
"""
@ascii_keywords function BinaryState(;
    M₁,
    M₂,
    χ⃗₁=nothing,
    χ⃗₂=nothing,
    χ₁ˡ=nothing,
    χ₂ˡ=nothing,
    R=nothing,
    v=nothing,
    Ω=nothing,
    Φ=0,
)
    vectors = !isnothing(χ⃗₁) || !isnothing(χ⃗₂) || !isnothing(R)
    components = !isnothing(χ₁ˡ) || !isnothing(χ₂ˡ)
    if vectors && components
        throw(
            ArgumentError(
                "\nThe spins are given either as the vectors `χ⃗₁` and `χ⃗₂`,\n" *
                "with the rotor `R`, or by their components `χ₁ˡ` and `χ₂ˡ`\n" *
                "along `ℓ̂`, but not in both ways at once.\n" *
                "See the docstring of `BinaryState`.",
            ),
        )
    end
    isnothing(v) == isnothing(Ω) && throw(
        ArgumentError(
            "\nThe orbit is given by exactly one of the frequency parameter\n" *
            "`v` and the frequency `Ω`.\n" *
            "See the docstring of `BinaryState`.",
        ),
    )
    # The formula of `Ω` in the vocabulary, `Ω = c³ v³ / (G M)`, inverted with `G = c = 1`.
    v = isnothing(v) ? cbrt((M₁ + M₂) * Ω) : v
    if vectors
        χ⃗₁, χ⃗₂, R = something(χ⃗₁, (0, 0, 0)), something(χ⃗₂, (0, 0, 0)), something(R, 1)
        return Quasispherical(; M₁, M₂, χ⃗₁, χ⃗₂, R, v, Φ)
    end
    return Quasicircular(; M₁, M₂, χ₁ˡ=something(χ₁ˡ, 0), χ₂ˡ=something(χ₂ˡ, 0), v, Φ)
end

"""
    BBH(; keywords...)

The binary of two black holes whose state [`BinaryState`](@ref)`(; keywords...)` makes, as
in `BBH(; M₁=0.6, M₂=0.4, χ⃗₁=(0.1, 0.2, 0.3), v=0.25)`.
"""
BBH(; keywords...) = BBH(BinaryState(; keywords...))

"""
    BHNS(; Λ₂, κ₂, λ₂, keywords...)

The binary of a black hole and a [`NeutronStar`](@ref), body 2, whose parameters are `Λ₂`,
`κ₂`, and `λ₂`, and whose state [`BinaryState`](@ref)`(; keywords...)` makes.
"""
@ascii_keywords function BHNS(; Λ₂, κ₂, λ₂, keywords...)
    return BHNS(BinaryState(; keywords...), NeutronStar(Λ₂, κ₂, λ₂))
end

"""
    NSNS(; Λ₁, κ₁, λ₁, Λ₂, κ₂, λ₂, keywords...)

The binary of two [`NeutronStar`](@ref)s, whose parameters are `Λ₁`, `κ₁`, and `λ₁` for
body 1 and `Λ₂`, `κ₂`, and `λ₂` for body 2, and whose state
[`BinaryState`](@ref)`(; keywords...)` makes.
"""
@ascii_keywords function NSNS(; Λ₁, κ₁, λ₁, Λ₂, κ₂, λ₂, keywords...)
    return NSNS(
        BinaryState(; keywords...), NeutronStar(Λ₁, κ₁, λ₁), NeutronStar(Λ₂, κ₂, λ₂)
    )
end
