@testitem "Doubling the masses scales an evolution exactly" setup = [
    ShortEvolutions, PrecessingBinaries
] begin
    # The defaults of an evolution are in proportion to the power of the total mass `M`
    # that their units need: the absolute tolerance of each stored number, the first step,
    # the smallest step, the span of time, and the latest frequency `Ωₗ`.  With `G = c = 1`,
    # a binary with twice the masses and the same `v`, `Φ`, and spins evolves in the same
    # way over twice the time, because every rate of change is halved and every step
    # doubled.  Doubling is exact in floating point, so the two evolutions must take the
    # same steps exactly, with the times and the masses doubled and every `v` and `Φ` equal.
    # This item checks that for an evolution that reaches `Ωₗ` at 0PN and for one that ends
    # by the smallest step at 3.5PN, and then, in both directions from `v = 1/4`, for a
    # binary whose spins precess and for one with aligned spins in each of the two states.
    # Every number of the state but the masses must be equal, which includes those of the
    # rotor.  A failure means that a default does not scale with the total mass, so that the
    # accuracy of an evolution would depend on the unit of mass.
    using PostNewtonian: terminated_by, times, states, M₁, M₂, Ω, TaylorT4

    function doubled(binary)
        m₁, m₂, others... = Tuple(binary.state)
        return BBH(typeof(binary.state)(2m₁, 2m₂, others...))
    end
    backward_too(binary) = (; Ωₑ=Ω(binary) / 2)
    forward_only(binary) = (;)
    whole = BBH(; M₁=0.6, M₂=0.4, χ⃗₁=(0.0, 0.0, 0.3), χ⃗₂=(0.0, 0.0, -0.2), v=0.25)
    lowest, higher = PNApproximation(0), PNApproximation(7//2)

    for (light, scheme, keywords) ∈ (
        (at(1//5), TaylorT1(lowest), forward_only),
        (at(9//20), TaylorT1(higher), forward_only),
        (at(1//4), TaylorT4(higher), backward_too),
        (whole, TaylorT1(higher), backward_too),
        (precessing(), TaylorT1(higher), backward_too),
        (precessing(), TaylorT4(higher), backward_too),
    )
        heavy = doubled(light)
        one = orbital_evolution(light, scheme; quiet=true, keywords(light)...)
        two = orbital_evolution(heavy, scheme; quiet=true, keywords(heavy)...)
        @test terminated_by(one) == terminated_by(two)
        @test times(two) == 2times(one)
        @test M₁.(two) == 2M₁.(one)
        @test M₂.(two) == 2M₂.(one)
        for (a, b) ∈ zip(states(one), states(two))
            @test Tuple(b)[3:end] == Tuple(a)[3:end]
        end
    end
end

@testitem "The solver's defaults are those of the documentation" begin
    # The docstring of `orbital_evolution` gives the defaults of the solver for the number
    # type `T` of the binary and its total mass `M`: the relative tolerance is
    # `ϵ = eps(T)^(11/16)`, the absolute tolerance of each stored number is `ϵ` times the
    # power of `M` in its unit, the first step is a hundredth of an orbit, and the smallest
    # step is `√eps(T) M`.  Doubling the masses, as in the item above, detects only an error
    # in a power of `M`.  This item compares each with its formula, for a binary of the
    # total mass 4 at `v = 1/4`, where an orbit takes `2π M/v³ = 512π`, in three number
    # types and to 8 roundings, so that any error in a factor or an exponent is detected.
    # It also compares the solver itself, `Vern9(lazy=false)`.  A failure means that every
    # evolution would have another accuracy than is documented, or another solver.
    using PostNewtonian: Vern9, solver_defaults

    for T ∈ (Float32, Float64, BigFloat)
        ϵ, tolerance = 8eps(T), eps(T)^(11//16)
        state = Quasicircular(T.((3, 1, 3//10, -1//5, 1//4, 0))...)
        defaults = solver_defaults(BBH(state))
        @test defaults.alg == Vern9(; lazy=false)
        @test defaults.reltol ≈ tolerance rtol = ϵ
        @test collect(defaults.abstol) ≈ tolerance * T[4, 4, 1, 1, 1, 1] rtol = ϵ
        @test defaults.dt ≈ 512T(π) / 100 rtol = ϵ
        @test defaults.dtmin ≈ 4sqrt(eps(T)) rtol = ϵ
    end
end

@testitem "The span of time ends at four Newtonian times to merger" setup = [
    ShortEvolutions, ToySchemes
] begin
    # The span of time of an evolution runs to four times the Newtonian estimate of the time
    # to merger, `5M/(256 ν v⁸)`, which is the time in which `v` of the Newtonian chirp
    # grows without bound, so that an evolution whose `v̇` falls toward zero without
    # changing sign still ends.  This item evolves a binary under the toy scheme `Crawling`,
    # whose `v` grows a thousand times more slowly than that of TaylorT1, and checks that
    # the evolution ends by `tspan` exactly at the end of that span, which is computed here
    # to within `ϵ = 8eps()`.  An evolution backward to the earliest frequency `Ωₑ` has a
    # span of its own, which runs to minus four times the estimate at `Ωₑ`.  The item
    # evolves the binary backward under TaylorT1 from `v = 1/5` to `v = 1/10`, and checks
    # that span to within `ϵ` too.  A failure means that an evolution that stalls could run
    # for as long as the solver allows, or end too soon.
    using PostNewtonian: terminated_by, times, M, ν, v, Ω
    using SciMLBase: ODESolution
    using .ToySchemes: Crawling

    ϵ = 8eps()
    binary = at(1//5)
    trajectory = orbital_evolution(binary, Crawling(PNApproximation(0)); quiet=true)
    @test terminated_by(trajectory) == (forward=:tspan,)
    merger = 5M(binary) / (256ν(binary) * v(binary)^8)
    @test ODESolution(trajectory).prob.tspan[1] == 0
    @test ODESolution(trajectory).prob.tspan[2] ≈ 4merger rtol = ϵ
    @test times(trajectory)[end] == ODESolution(trajectory).prob.tspan[2]

    early = at(1//10)
    both = short_evolution(; order=0, Ωₑ=Ω(early))
    merger_early = 5M(early) / (256ν(early) * v(early)^8)
    @test terminated_by(both) == (backward=:Ωₑ, forward=:Ωₗ)
    @test ODESolution(both, :backward).prob.tspan[1] == 0
    @test ODESolution(both, :backward).prob.tspan[2] ≈ -4merger_early rtol = ϵ
end

@testitem "A short evolution backward from a late start reaches Ωₑ" setup = [
    ShortEvolutions
] begin
    # The span of time of an evolution backward to `Ωₑ` must be long enough for one that
    # starts late and is short, where `v̇` may be far below its Newtonian value.  This item
    # evolves a binary under TaylorT1 at 1PN from `v = 9/20` back to 21/50, over which `v̇`
    # is from 0.15 to 0.31 of that value.  The evolution lasts 4.3 times the difference
    # between the Newtonian times to merger at its two ends, and 1.8 times the one at `Ωₑ`.
    # So a span of four times the difference would end it by `tspan`, short of `Ωₑ`, and
    # one of four times the time at `Ωₑ` must not.  A failure means that a trajectory could
    # begin later than it was asked to, although the binary was once at `Ωₑ`.
    using PostNewtonian: terminated_by, Ω

    Ωₑ = Ω(at(21//50))
    both = short_evolution(; order=1, v₀=9//20, vₗ=23//50, Ωₑ, quiet=true)
    @test terminated_by(both) == (backward=:Ωₑ, forward=:Ωₗ)
end

@testitem "The times of an evolution have the number type of the binary" begin
    # The span of time of an evolution backward is computed from the earliest frequency
    # `Ωₑ`, which may be given in another number type than the binary's, such as the literal
    # 0.02 for a binary of `Float32`.  If the times of the two directions then had different
    # types, those of the trajectory would have the abstract type `AbstractFloat`.  This
    # item gives a `Float64` value of `Ωₑ` to a `Float32` binary, and a `BigFloat` value to
    # a `Float64` one, and checks that the times have the type of the binary, exactly.  A
    # failure means that whatever is computed from the times would be slow, or would have
    # another type than the binary's.
    using PostNewtonian: times

    scheme = TaylorT1(PNApproximation(7//2))
    for (T, Ωₑ) ∈ ((Float32, 0.02), (Float64, big"0.02"))
        binary = BBH(Quasicircular(T.((6//10, 4//10, 3//10, -1//5, 3//10, 0))...))
        trajectory = orbital_evolution(binary, scheme; Ωₑ, Ωₗ=0.04)
        @test eltype(times(trajectory)) === T
    end
end
