@testmodule ToySchemes begin
    # Toy schemes that end an evolution in chosen ways, for the tests of the conditions that
    # end an evolution.  `Ceiling(scheme, ceiling)` evolves as `scheme` does, and its
    # termination adds the condition `ceiling - v`, so an evolution stops after the step at
    # which `v` passes `ceiling`.  `Crawling(approximation)` evolves `v` a thousand times
    # more slowly than TaylorT1, so that an evolution reaches the end of its span of time
    # first.  `Edge(scheme, edge)` evolves as `scheme` does while `v` is below `edge`, above
    # which its tangent raises a `DomainError`, as a formula does outside its domain.
    using PostNewtonian: PostNewtonian, Binary, Scheme, TaylorT1, approximation
    using PostNewtonian: tangent, termination, v, Φ, Ω, v̇ₜ₁

    struct Ceiling{S,T} <: Scheme
        scheme::S
        ceiling::T
    end
    PostNewtonian.approximation(scheme::Ceiling) = approximation(scheme.scheme)
    PostNewtonian.tangent(binary::Binary, scheme::Ceiling) = tangent(binary, scheme.scheme)
    function PostNewtonian.termination(binary, rates, scheme::Ceiling)
        conditions = termination(binary, rates, scheme.scheme)
        return (; conditions..., ceiling=scheme.ceiling - v(binary))
    end

    struct Crawling{A} <: Scheme
        approximation::A
    end
    PostNewtonian.approximation(scheme::Crawling) = scheme.approximation
    function PostNewtonian.tangent(binary::Binary, scheme::Crawling)
        a = approximation(scheme)
        return tangent(binary, v => v̇ₜ₁(binary, a) / 1000, Φ => Ω(binary, a))
    end
    function PostNewtonian.termination(binary, rates, scheme::Crawling)
        return termination(binary, rates, TaylorT1(approximation(scheme)))
    end

    struct Edge{S,T} <: Scheme
        scheme::S
        edge::T
    end
    PostNewtonian.approximation(scheme::Edge) = approximation(scheme.scheme)
    function PostNewtonian.tangent(binary::Binary, scheme::Edge)
        v(binary) < scheme.edge && return tangent(binary, scheme.scheme)
        throw(DomainError(v(binary), "This toy scheme does not have a tangent here."))
    end
    function PostNewtonian.termination(binary, rates, scheme::Edge)
        return termination(binary, rates, scheme.scheme)
    end
end

@testitem "terminated_by names the condition that ended an evolution" setup = [
    ShortEvolutions, ToySchemes
] begin
    # `terminated_by(trajectory)` names the condition that ended the forward evolution: `Ωₗ`
    # where the binary reached the latest frequency, a name of the scheme's termination
    # where that condition stopped being positive after a step, `dtmin` where a step became
    # as short as the smallest step, the solver's return code `Terminated` where a callback
    # of the caller's ended it, and `tspan` at the end of the span of time, which is tested
    # with the defaults.  This item ends an evolution in each of these ways and checks the
    # name and where the evolution stopped: the toy scheme `Ceiling` stops after the step at
    # which `v` passes `3/10`; the caller's callback, which does not save anything, stops
    # after the step at which the time passes `1000M`; and at 3.5PN the derivative `ℰ′` of
    # the energy approaches zero near `v = 0.53`, so `v̇ = -(ℱ + Ṁ₁ + Ṁ₂)/ℰ′` grows without
    # bound, and the steps shrink until they are as short as the smallest step.  A failure
    # means that the reason given for the end of an evolution is not the reason that it
    # ended.
    using PostNewtonian: terminated_by, times, v
    using .ToySchemes: Ceiling
    using SciMLBase: DiscreteCallback, terminate!

    newtonian = TaylorT1(PNApproximation(0))
    @test terminated_by(short_evolution()) == (forward=:Ωₗ,)

    trajectory = orbital_evolution(at(1//5), Ceiling(newtonian, 3//10); quiet=true)
    @test terminated_by(trajectory) == (forward=:ceiling,)
    @test v(trajectory[end - 1]) < 3//10 ≤ v(trajectory[end])

    late = DiscreteCallback(
        (_, t, _) -> t > 1000, terminate!; save_positions=(false, false)
    )
    trajectory = orbital_evolution(at(1//5), newtonian; callback=late, quiet=true)
    @test terminated_by(trajectory) == (forward=:Terminated,)
    @test times(trajectory)[end - 1] ≤ 1000 < times(trajectory)[end]

    trajectory = orbital_evolution(at(9//20), TaylorT1(PNApproximation(7//2)); quiet=true)
    @test terminated_by(trajectory) == (forward=:dtmin,)
    @test 1//2 < v(trajectory[end]) < 3//5
end

@testitem "An evolution does not store a state that is not finite" setup = [
    ShortEvolutions, ToySchemes
] begin
    # The solver accepts a step as short as its smallest one, and with `adaptive = false` it
    # accepts every step, even where the numbers of the step are not finite.  The evolution
    # then ends by `nonfinite`, and the last state must be the finite one before that step.
    # The toy scheme `Edge` does not have a tangent where `v ≥ 3/10`, so with steps of a
    # fixed length one step must end at `NaN`, and the evolution must end below `v = 3/10`.
    # The other evolutions, in `Float32` at 3PN, end by such a step at the smallest length:
    # near `v = 0.52` under TaylorT1, 0.97 under TaylorT4, and 0.56 under TaylorT5.  Every
    # state must be finite for each way of saving the steps: all of them, those at chosen
    # times, or only the first and the last.  A failure means that a trajectory could end
    # with numbers that are not those of any binary.
    using PostNewtonian: states, terminated_by, v, TaylorT4, TaylorT5
    using .ToySchemes: Edge

    edge = Edge(TaylorT1(PNApproximation(0)), 3//10)
    state = Quasicircular(Float32.((6//10, 4//10, 3//10, -1//5, 1//5, 0))...)
    for saving ∈ ((;), (; saveat=50), (; save_everystep=false))
        trajectory = orbital_evolution(
            at(1//5), edge; adaptive=false, dt=100.0, quiet=true, saving...
        )
        @test terminated_by(trajectory) == (forward=:nonfinite,)
        @test 1//5 < v(trajectory[end]) < 3//10
        @test all(u -> all(isfinite, u), states(trajectory))

        for Taylor ∈ (TaylorT1, TaylorT4, TaylorT5)
            scheme = Taylor(PNApproximation(3))
            trajectory = orbital_evolution(BBH(state), scheme; quiet=true, saving...)
            @test 1//2 < v(trajectory[end]) < 1
            @test all(u -> all(isfinite, u), states(trajectory))
        end
    end
end
