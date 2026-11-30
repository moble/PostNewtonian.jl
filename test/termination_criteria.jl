@testsnippet MockIntegrator begin
    using SciMLBase: SciMLBase

    # The least that the stopping conditions read from an integrator: the state `u` and the
    # step `dt`.  `terminate!` only records that it was called.
    mutable struct MockIntegrator <:
                   SciMLBase.DEIntegrator{Nothing,true,Vector{Float64},Float64}
        u::Vector{Float64}
        dt::Float64
        terminated::Bool
    end
    MockIntegrator(u, dt) = MockIntegrator(u, dt, false)
    SciMLBase.terminate!(integrator::MockIntegrator, args...) =
        (integrator.terminated = true)

    # The discrete callback in a `CallbackSet` that comes from `dtmin_terminator`; it is the
    # first discrete callback in both default sets.
    dtmin_callback(callbacks) = first(callbacks.discrete_callbacks)
end

@testitem "dtmin_terminator stops the evolution in either direction" setup = [
    MockIntegrator
] begin
    # The backward set of stopping conditions used to pass the system itself where the
    # terminator needs its type, so the terminator raised a `MethodError` the first time it
    # fired, which happened for total masses below about 2⁻³⁶.
    pnsystem = BBH(; M₁=0.4, M₂=0.6, χ⃗₁=[0.0, 0.5, 0.8], χ⃗₂=[0.8, 0.0, 0.5], v=0.2)
    for callbacks ∈ (
        PostNewtonian.default_termination_criteria_forwards(pnsystem, 0.5, true),
        PostNewtonian.default_termination_criteria_backwards(pnsystem, 0.1, true),
    )
        integrator = MockIntegrator(copy(pnsystem.state), 1e-12)
        callback = dtmin_callback(callbacks)
        @test callback.condition(integrator.u, 0.0, integrator)
        @test_logs (:warn, r"time-step size has become very small") callback.affect!(
            integrator
        )
        @test integrator.terminated
    end
end

@testitem "dtmin_terminator's threshold is proportional to the total mass" setup = [
    MockIntegrator
] begin
    # The threshold was √eps in whatever unit of time the masses happened to use, so an
    # evolution with a total mass of 2⁻²⁴ stopped at v = 0.82 instead of 1, and one with a
    # total mass of 2⁻³⁰ stopped after one step.  It must be √eps times the total mass.
    for σ ∈ (2.0^-40, 2.0^-12, 1.0, 2.0^40)
        pnsystem = BBH(; M₁=0.4σ, M₂=0.6σ, χ⃗₁=[0.0, 0.5, 0.8], χ⃗₂=[0.8, 0.0, 0.5], v=0.2)
        callbacks = PostNewtonian.default_termination_criteria_forwards(pnsystem, 0.5, true)
        callback = dtmin_callback(callbacks)
        below = MockIntegrator(copy(pnsystem.state), 0.5 * √eps() * σ)
        above = MockIntegrator(copy(pnsystem.state), 2.0 * √eps() * σ)
        @test callback.condition(below.u, 0.0, below)
        @test !callback.condition(above.u, 0.0, above)
    end
end
