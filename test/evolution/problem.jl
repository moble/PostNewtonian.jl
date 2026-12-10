@testitem "The problem of an evolution has the layout of the state" setup = [
    ShortEvolutions, Allocations
] begin
    # `ODEProblem(binary, scheme, tspan)` is the problem of evolving `binary` under `scheme`
    # for the solvers of SciMLBase: out of place, with the state of `binary` as its initial
    # value, so the solver's vector has the layout of the state.  Its right-hand side
    # relabels the solver's vector as a state of the same type, with the number type of the
    # vector, makes a binary with the parameters of `binary`, and returns the tangent of the
    # scheme there.  This item checks the initial value, the span, and that the problem is
    # out of place, and compares the right-hand side exactly with the tangent at the initial
    # state, at another state given as a plain static vector, and on dual numbers in `v`,
    # whose values must be the tangent, and whose partial of the rate of `Φ` must be
    # `∂Ω/∂v = 3v²/M` to within `ϵ = 8eps()`.  It also checks that keywords reach the
    # problem, and that the right-hand side does not allocate.  A failure means that the
    # solver would evolve numbers in a different order from the state, or with a different
    # tangent.
    using PostNewtonian: tangent
    using SciMLBase: SciMLBase, ODEProblem, DiscreteCallback, terminate!
    using StaticArrays: SVector
    using ForwardDiff: Dual, value, partials

    binary = at(1//5)
    scheme = TaylorT1(PNApproximation(7//2))
    problem = ODEProblem(binary, scheme, (0.0, 1000.0))
    @test problem.u0 === binary.state
    @test problem.tspan == (0.0, 1000.0)
    @test !SciMLBase.isinplace(problem)
    @test problem.f(problem.u0, problem.p, 0.0) == tangent(binary, scheme)

    other = at(3//10)
    @test problem.f(SVector(Tuple(other.state)), problem.p, 0.0) == tangent(other, scheme)
    @test allocations(problem.f, problem.u0, problem.p, 0.0) == 0

    seeded = SVector(Dual.(Tuple(other.state), (0, 0, 0, 0, 1, 0))...)
    rates = problem.f(seeded, problem.p, 0.0)
    @test rates isa Quasicircular{eltype(seeded)}
    @test value.(rates) == tangent(other, scheme)
    @test partials(rates.Φ)[1] ≈ 3 * 0.3^2 rtol = 8eps()

    late = DiscreteCallback((_, t, _) -> t > 1000, terminate!)
    @test ODEProblem(binary, scheme, (0.0, 1000.0); callback=late).kwargs[:callback] ===
        late
end
