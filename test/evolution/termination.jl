@testmodule ToySchemes begin
    # Toy schemes that end an evolution in chosen ways, for the tests of the conditions that
    # end an evolution.  `Ceiling(scheme, ceiling)` evolves as `scheme` does, and its
    # termination adds the condition `ceiling - v`, so an evolution stops after the step at
    # which `v` passes `ceiling`.  `Crawling(approximation)` evolves `v` a thousand times
    # more slowly than TaylorT1, so that an evolution reaches the end of its span of time
    # first.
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
    # the energy approaches zero near `v = 0.53`, so `v̇ = -ℱ/ℰ′` grows without bound, and
    # the steps shrink until they are as short as the smallest step.  A failure means that
    # the reason given for the end of an evolution is not the reason that it ended.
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
