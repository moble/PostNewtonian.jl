# Example binaries: named configurations from numerical relativity, and random binaries
# drawn from the prior with which LIGO, Virgo, and KAGRA analyze events.

"""
    superkick(; χ=99//100, v=1//5)
    superkick(; chi=99//100, v=1//5)

A binary of two black holes in the "superkick" configuration: equal masses, and spins of
equal magnitude `χ` that point in opposite directions in the orbital plane.

[CampanelliEtAl2007a](@citet) predicted that these spins give the remnant a large recoil,
and [GonzalezEtAl2007](@citet) and [CampanelliEtAl2007b](@citet) found it in simulations.
The recoil depends on the azimuth of the spins near the merger, as a sinusoid, so this
binary is one member of a family.

The spins are `χ⃗₁ = χ 𝐢` and `χ⃗₂ = -χ 𝐢`, along the separation [`n̂`](@ref) at the start,
since the rotor is the identity and the phase is 0.  The state is
[`Quasispherical`](@ref PostNewtonian.Quasispherical).  The rates of absorption, such as
[`Ṁ₁`](@ref), are `NaN` for a spin that lies exactly along `n̂`, so this binary can't be
evolved under the [`TaylorT`](@ref) schemes.  The recoil itself is made in the merger, which
post-Newtonian approximations do not describe.  The configuration of [`hangup_kick`](@ref)
gives a recoil larger by about a third for nearly maximal spins
[LoustoZlochower2011](@cite).
"""
@ascii_keywords function superkick(; χ=99//100, v=1//5)
    return BBH(; M₁=1//2, M₂=1//2, χ⃗₁=(χ, 0, 0), χ⃗₂=(-χ, 0, 0), v)
end

"""
    hangup_kick(; χ=97//100, θ=deg2rad(50.98), ϕ=deg2rad(30), v=1//5)
    hangup_kick(; chi=97//100, theta=deg2rad(50.98), phi=deg2rad(30), v=1//5)

A binary of two black holes in the "hangup kick" configuration of
[LoustoZlochower2011](@citet), which gives a larger recoil than [`superkick`](@ref): equal
masses, and spins of equal magnitude `χ` at the same polar angle `θ` from the orbital axis,
whose projections on the orbital plane are opposite.

The spins are `χ⃗₁ = χ (sin θ cos ϕ 𝐢 + sin θ sin ϕ 𝐣 + cos θ 𝐤)` and
`χ⃗₂ = χ (-sin θ cos ϕ 𝐢 - sin θ sin ϕ 𝐣 + cos θ 𝐤)`, so that `ϕ` is the angle between the
separation [`n̂`](@ref) and the projection of `χ⃗₁`, as in Fig. 1 of [LoustoHealy2019](@cite),
which is the source of the default `χ`, `θ`, and `ϕ`.  The spins of its eight simulations
have the magnitude 0.97, for which the fit of [LoustoZlochower2011](@cite) predicts the
largest recoil at `θ = 50.98°`, and the simulations differ in `ϕ`.  The recoil was largest
for `ϕ = 30°`, but the simulations start much closer to the merger, at a separation of `9M`.
At the default `v`, an angle of 30° doesn't have this meaning.  The default angles are
computed in the floating-point type of `χ`.  The state is
[`Quasispherical`](@ref PostNewtonian.Quasispherical).
"""
@ascii_keywords function hangup_kick(;
    χ=97//100, θ=deg2rad(5098 * float(one(χ)) / 100), ϕ=deg2rad(30 * float(one(χ))), v=1//5
)
    in_plane = (sin(θ) * cos(ϕ), sin(θ) * sin(ϕ))
    χ⃗₁ = χ .* (in_plane..., cos(θ))
    χ⃗₂ = χ .* (.-in_plane..., cos(θ))
    return BBH(; M₁=1//2, M₂=1//2, χ⃗₁, χ⃗₂, v)
end

"""
    LVKPrior(BBH, T=Float64; δₘₐₓ=7//9, χₘₐₓ=99//100, v=1//5)

The prior from which `rand` draws a binary of two black holes, as in `rand(LVKPrior(BBH))`,
or `rand(BBH)` for short, with numbers of the type `T`.

This is the prior with which the LIGO, Virgo, and KAGRA collaborations (the LVK) analyze
each event, in Sec. 5.5 of [AbacEtAl2026](@cite), with the default ranges of their sampling
software, Bilby [AshtonEtAl2018](@cite).  The total mass is 1, and the prior is uniform in
both masses, so the mass difference ratio [`δ`](@ref) is uniform on `[0, δₘₐₓ]`, with
`M₁ ≥ M₂`.  Bilby's smallest mass ratio, 1/8, is `δₘₐₓ = 7/9`.  The magnitude of each
spin is uniform on `[0, χₘₐₓ]`, and its direction is isotropic.  The rotor [`R`](@ref) is
uniform on the rotations, so that the orbit's orientation is isotropic.  The frequency
parameter [`v`](@ref) is fixed at the value of the keyword `v`, and the phase [`Φ`](@ref)
is 0, because the orientation is in the rotor.

The state of a draw is a [`Quasispherical`](@ref PostNewtonian.Quasispherical) state, and
`aligned(rand(BBH))` is a draw from Bilby's prior for aligned spins.  The keywords may be
spelled `delta_max` and `chi_max`.  Many binaries are drawn from the prior, as in
`rand(LVKPrior(BBH), 3)`, whose element type is concrete, rather than from the type, as in
`rand(BBH, 3)`, which is a `Vector{BBH}`.
"""
struct LVKPrior{B,T}
    δₘₐₓ::T
    χₘₐₓ::T
    v::T
end

@ascii_keywords function LVKPrior(
    ::Type{BBH}, ::Type{T}=Float64; δₘₐₓ=7//9, χₘₐₓ=99//100, v=1//5
) where {T}
    return LVKPrior{BBH,T}(δₘₐₓ, χₘₐₓ, v)
end

Base.eltype(::Type{LVKPrior{BBH,T}}) where {T} = BBH{Quasispherical{T}}

function Base.rand(rng::AbstractRNG, sampler::Random.SamplerTrivial{<:LVKPrior{BBH}})
    prior = sampler[]
    T = typeof(prior.v)
    δ = prior.δₘₐₓ * rand(rng, T)
    χ⃗₁ = prior.χₘₐₓ * rand(rng, T) * LinearAlgebra.normalize(randn(rng, QuatVec{T}))
    χ⃗₂ = prior.χₘₐₓ * rand(rng, T) * LinearAlgebra.normalize(randn(rng, QuatVec{T}))
    R = randn(rng, Rotor{T})
    return BBH(Quasispherical(; M₁=(1 + δ) / 2, M₂=(1 - δ) / 2, χ⃗₁, χ⃗₂, R, prior.v))
end

# This method is for `BBH` exactly, because `rand(T)` returns a `T`.
Base.rand(rng::AbstractRNG, ::Random.SamplerType{BBH}) = rand(rng, LVKPrior(BBH))
