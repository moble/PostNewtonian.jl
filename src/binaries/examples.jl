# Random binaries, drawn from the prior with which LIGO, Virgo, and KAGRA analyze events.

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
