@testitem "Draws from `LVKPrior` follow the distributions of the prior" begin
    # The prior of the LVK makes the mass difference ratio `δ` uniform on `[0, 7/9]`, the
    # magnitude of each spin uniform on `[0, 0.99]`, the cosine of each spin's tilt from
    # `ℓ̂` uniform on `[-1, 1]`, and `ℓ̂ ⋅ 𝐤` uniform on `[-1, 1]`, since the rotor is
    # uniform on the rotations.  The aligned spin `χ₁ˡ` then has the density
    # `ln(a/|χ|)/(2a)` of Bilby's `AlignedSpin` prior, with `a = 0.99`.  The directions of
    # the spins are isotropic and independent, and the frame is turned about `ℓ̂` as well,
    # so a component of `χ⃗₁ / χ₁` or of `χ⃗₂ / χ₂` in the inertial frame, `n̂ ⋅ 𝐢`, and the
    # cosine of the angle between the spins are each uniform on `[-1, 1]`; without these,
    # spins along a fixed direction, or a frame never turned about `ℓ̂`, would pass, since
    # the quantities above depend only on the angles to `ℓ̂`.  This item compares
    # each with its distribution function by the Kolmogorov–Smirnov distance, the largest
    # difference between the fraction of the `N = 10^4` draws below a value and the
    # distribution function there.  The bound `1.95/√N`, about 0.02, is exceeded by
    # chance once in a thousand times, and the seed is fixed, so the item is deterministic,
    # and a distribution function wrong by about 2% somewhere is detected.
    using PostNewtonian: LVKPrior, δ, χ₁, χ₂, χ₁ˡ, χ₂ˡ, χ⃗₁, χ⃗₂, n̂, ℓ̂, aligned
    using Random: Xoshiro

    N = 10^4
    draws = rand(Xoshiro(1), LVKPrior(BBH), N)
    function distance(samples, F)
        sorted = sort(samples)
        return maximum(
            max(i / N - F(sorted[i]), F(sorted[i]) - (i - 1) / N) for i ∈ eachindex(sorted)
        )
    end
    bound = 1.95 / √N

    a = 0.99
    uniform(x) = clamp((x + 1) / 2, 0, 1)
    aligned_spin(χ) =
        χ == 0 ? 1 / 2 : 1 / 2 + sign(χ) * abs(χ) / (2a) * (1 + log(a / abs(χ)))
    @test distance(δ.(draws), x -> x / (7 / 9)) < bound
    @test distance(χ₁.(draws), x -> x / a) < bound
    @test distance(χ₂.(draws), x -> x / a) < bound
    @test distance(χ₁ˡ.(draws) ./ χ₁.(draws), uniform) < bound
    @test distance(χ₂ˡ.(draws) ./ χ₂.(draws), uniform) < bound
    @test distance([ℓ̂(binary).z for binary ∈ draws], uniform) < bound
    @test distance(χ₁ˡ.(aligned.(draws)), aligned_spin) < bound
    @test distance(χ₂ˡ.(aligned.(draws)), aligned_spin) < bound
    cosine(u, w) = (u.x * w.x + u.y * w.y + u.z * w.z) / (abs(u) * abs(w))
    @test distance([χ⃗₁(binary).x / χ₁(binary) for binary ∈ draws], uniform) < bound
    @test distance([χ⃗₂(binary).y / χ₂(binary) for binary ∈ draws], uniform) < bound
    @test distance([n̂(binary).x for binary ∈ draws], uniform) < bound
    @test distance([cosine(χ⃗₁(binary), χ⃗₂(binary)) for binary ∈ draws], uniform) < bound
end

@testitem "`rand` draws binaries of the prior's `eltype`" begin
    # `rand(BBH)` and `rand(LVKPrior(BBH, T))` draw a `BBH{Quasispherical{T}}`, which is
    # `eltype` of the prior, and `rand(prior, 3)` is a vector of three draws.  This item
    # checks those types exactly, for `Float64`, `Float32`, and `BigFloat`; that each draw
    # has `M₁ ≥ M₂` and a total mass of 1 to within `ϵ = 8eps()` of its type; that
    # `δₘₐₓ` and `χₘₐₓ`, in either spelling, bound the draws; and that `v` is the prior's.
    # A failure means that a draw would not be the binary that its prior describes.
    using PostNewtonian: LVKPrior, Quasispherical, M₁, M₂, M, δ, χ₁, χ₂, v
    using Random: Xoshiro

    @test rand(BBH) isa eltype(LVKPrior(BBH))
    @test eltype(LVKPrior(BBH)) === BBH{Quasispherical{Float64}}
    for T ∈ (Float64, Float32, BigFloat)
        ϵ = 8eps(T)
        prior = LVKPrior(BBH, T)
        draws = rand(Xoshiro(2), prior, 3)
        @test draws isa Vector{BBH{Quasispherical{T}}}
        @test length(draws) == 3
        for binary ∈ draws
            @test M₁(binary) ≥ M₂(binary)
            @test M(binary) ≈ 1 rtol = ϵ
            @test v(binary) == T(1//5)
        end
    end

    narrow = LVKPrior(BBH; delta_max=0.1, chi_max=0.2, v=0.3)
    @test narrow === LVKPrior(BBH; δₘₐₓ=0.1, χₘₐₓ=0.2, v=0.3)
    draws = rand(Xoshiro(3), narrow, 100)
    @test all(binary -> δ(binary) ≤ 0.1, draws)
    @test all(binary -> max(χ₁(binary), χ₂(binary)) ≤ 0.2, draws)
    @test all(binary -> v(binary) == 0.3, draws)
end

@testitem "The named examples have the spins of their papers" begin
    # `superkick` has equal masses and opposite spins of magnitude `χ` in the orbital
    # plane, and `hangup_kick` has equal masses and spins of magnitude `χ` at the polar
    # angle `θ` from the orbital axis `ℓ̂ = 𝐤`, whose projections on the orbital plane are
    # opposite, at the angle `ϕ` from the separation `n̂ = 𝐢`.  This item checks the masses
    # and the symmetries of the spins exactly, and the magnitudes and the angles to within
    # `ϵ = 8eps()`, since they pass through a square root and trigonometric functions,
    # with the defaults of each and with keywords in either spelling.  A failure means
    # that an example would not be the configuration of its paper.
    using PostNewtonian: superkick, hangup_kick, M₁, M₂, v, χ⃗₁, χ⃗₂, ℓ̂, n̂
    using Quaternionic: 𝐢, 𝐤
    ϵ = 8eps()

    kick = superkick()
    @test (M₁(kick), M₂(kick), v(kick)) === (0.5, 0.5, 0.2)
    @test (ℓ̂(kick), n̂(kick)) == (𝐤, 𝐢)
    @test χ⃗₂(kick) == -χ⃗₁(kick)
    @test χ⃗₁(kick).z == 0
    @test abs(χ⃗₁(kick)) ≈ 0.99 rtol = ϵ
    @test superkick(; chi=0.5, v=0.3) === superkick(; χ=0.5, v=0.3)
    @test abs(χ⃗₁(superkick(; χ=0.5))) ≈ 0.5 rtol = ϵ

    for (hangup, χ, θ, ϕ) ∈ (
        (hangup_kick(), 0.97, deg2rad(50.98), deg2rad(30)),
        (hangup_kick(; chi=0.5, theta=1.0, phi=2.0), 0.5, 1.0, 2.0),
    )
        @test (M₁(hangup), M₂(hangup)) === (0.5, 0.5)
        spin₁, spin₂ = χ⃗₁(hangup), χ⃗₂(hangup)
        @test (spin₂.x, spin₂.y, spin₂.z) == (-spin₁.x, -spin₁.y, spin₁.z)
        @test abs(spin₁) ≈ χ rtol = ϵ
        @test spin₁.z / abs(spin₁) ≈ cos(θ) rtol = ϵ
        @test atan(spin₁.y, spin₁.x) ≈ ϕ rtol = ϵ
    end
    @test hangup_kick(; chi=0.5, theta=1.0, phi=2.0) === hangup_kick(; χ=0.5, θ=1.0, ϕ=2.0)
end
