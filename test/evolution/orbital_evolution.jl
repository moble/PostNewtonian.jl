@testsnippet ShortEvolutions begin
    # A short evolution for the tests of trajectories and waveforms: a binary of two black
    # holes with unequal masses and spins along `ℓ̂`, evolved under TaylorT1 at 3.5PN from
    # `v = 1/5` to the frequency of the same binary at `v = 2/5`, which takes a few dozen
    # steps.  `at(u)` is that binary at `v = u`.
    using PostNewtonian: Ω

    at(u) = BBH(Quasicircular(0.6, 0.4, 0.3, -0.2, float(u), 0.0))
    function short_evolution(; order=7//2, v₀=1//5, vₗ=2//5)
        scheme = TaylorT1(PNApproximation(order))
        return orbital_evolution(at(v₀), scheme; Ωₗ=Ω(at(vₗ)))
    end
end

@testitem "An evolution stops at the latest frequency Ωₗ" setup = [ShortEvolutions] begin
    # An evolution ends where the frequency `Ω` reaches the latest frequency `Ωₗ`, which is
    # the frequency at `v = 1` unless it is given.  The moment is located on the solver's
    # dense output by a search that narrows to adjacent floating-point times, so `Ω` at the
    # last step differs from `Ωₗ` by at most `Ω̇` times the spacing of floating-point
    # numbers at the final time, `eps(t)`, plus a few roundings of `Ω`, `8eps(Ωₗ)`.  This
    # item checks that bound and that `terminated_by` names `Ωₗ`, for an evolution at 0PN
    # from `v = 1/5` under the default `Ωₗ`, where `Ω̇ = 3v²v̇/M` is about `5/M²` and the
    # bound is about `2e-11` relative, for evolutions at 3.5PN to a given `Ωₗ` in `Float64`
    # and `Double64`, and for one at 0PN in `Float32`.  A failure means that the evolution
    # stopped somewhere other than where it was asked to, or named the wrong reason.
    using DoubleFloats: Double64
    using PostNewtonian: scheme, tangent, terminated_by, times, v, M, Ω

    function final_error(trajectory, Ωₗ)
        last = trajectory[end]
        Ω̇ = 3v(last)^2 * v(tangent(last, scheme(trajectory))) / M(last)
        return abs(Ω(last) - Ωₗ), Ω̇ * eps(times(trajectory)[end]) + 8eps(Ωₗ)
    end

    newtonian = TaylorT1(PNApproximation(0))
    trajectory = orbital_evolution(at(1//5), newtonian)
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    gap, bound = final_error(trajectory, Ω(at(1)))
    @test gap ≤ bound

    trajectory = short_evolution()
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    gap, bound = final_error(trajectory, Ω(at(2//5)))
    @test gap ≤ bound

    precise(u) = BBH(Quasicircular(Double64.((6//10, 4//10, 3//10, -1//5, u, 0))...))
    Ωₗ = Ω(precise(2//5))
    trajectory = orbital_evolution(precise(3//10), TaylorT1(PNApproximation(7//2)); Ωₗ)
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    @test eltype(times(trajectory)) === Double64
    gap, bound = final_error(trajectory, Ωₗ)
    @test gap ≤ bound

    single(u) = BBH(Quasicircular(Float32.((6//10, 4//10, 3//10, -1//5, u, 0))...))
    Ωₗ = Ω(single(2//5))
    trajectory = orbital_evolution(single(1//5), newtonian; Ωₗ)
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    @test eltype(times(trajectory)) === Float32
    gap, bound = final_error(trajectory, Ωₗ)
    @test gap ≤ bound
end

@testitem "Keywords that choose what is saved are refused" setup = [ShortEvolutions] begin
    # A trajectory is the whole of the solver's output, so the keywords of the solver that
    # choose what it saves, `saveat`, `save_everystep`, `save_idxs`, `save_start`,
    # `save_end`, `save_on`, and `dense`, are refused by `orbital_evolution` with an
    # `ArgumentError`, in whose message each one that was given is named.  The earliest
    # frequency `Ωₑ` is the end of an evolution backward in time, which is not written yet,
    # so giving it raises an `ArgumentError` about the backward evolution.  A failure means
    # that a trajectory could be returned without its dense output or steps, or that a
    # request for a backward evolution would be ignored.
    using PostNewtonian: Ω
    scheme = TaylorT1(PNApproximation(0))
    keywords = (
        :saveat, :save_everystep, :save_idxs, :save_start, :save_end, :save_on, :dense
    )
    for keyword ∈ keywords
        given = NamedTuple{(keyword,)}((false,))
        @test_throws ArgumentError orbital_evolution(at(1//5), scheme; given...)
        @test_throws "Got `$keyword`." orbital_evolution(at(1//5), scheme; given...)
    end
    @test_throws "Got `saveat`, `dense`." orbital_evolution(
        at(1//5), scheme; saveat=1.0, dense=false
    )
    @test_throws ArgumentError orbital_evolution(at(1//5), scheme; Ωₑ=Ω(at(1//10)))
    @test_throws "backward in time" orbital_evolution(at(1//5), scheme; Ωₑ=Ω(at(1//10)))
end

@testitem "The inputs of an evolution are checked before it starts" setup = [
    ShortEvolutions
] begin
    # Before the solver starts, `orbital_evolution` checks that the tangent of the scheme at
    # the binary is finite, that every condition of the scheme's termination is positive,
    # and that `Ωₗ` is above the frequency of the binary, and it raises an `ArgumentError`
    # otherwise.  This item breaks each in turn: a binary without mass, whose frequency
    # `v³/M` is infinite; a spin of magnitude above 1, whose condition `χ₁deficit` is
    # negative; and
    # an `Ωₗ` at or below the frequency of the binary.  A failure means that the solver
    # would be started on a binary that it cannot evolve, and the problem would be reported
    # later, or not at all.
    using PostNewtonian: Ω
    scheme = TaylorT1(PNApproximation(0))
    massless = BBH(Quasicircular(0.0, 0.0, 0.3, -0.2, 0.2, 0.0))
    spinning = BBH(Quasicircular(0.6, 0.4, 1.01, -0.2, 0.2, 0.0))
    @test_throws "are not finite" orbital_evolution(massless, scheme)
    @test_throws "Condition: `χ₁deficit =" orbital_evolution(spinning, scheme)
    for Ωₗ ∈ (Ω(at(1//5)), Ω(at(1//10)))
        @test_throws ArgumentError orbital_evolution(at(1//5), scheme; Ωₗ)
        @test_throws "is not above the frequency" orbital_evolution(at(1//5), scheme; Ωₗ)
    end
end

@testitem "An evolution that ends early warns unless quiet" setup = [
    ShortEvolutions, ToySchemes
] begin
    # An evolution that ends for any reason but the latest frequency `Ωₗ` logs a warning
    # that names the condition, unless `quiet` is true, because the caller asked for the
    # evolution to reach `Ωₗ`.  This item ends an evolution early by a condition of the toy
    # scheme `Ceiling`, and checks the warning, and that the same evolution when it is
    # quiet, or an evolution that reaches `Ωₗ`, does not log anything.  It also ends an
    # evolution with the solver's keyword `maxiters`, which passes through to the solver,
    # whose own warning is allowed here.  A failure means that an evolution could end early
    # without anyone being told, or that a quiet evolution would still log.
    using PostNewtonian: terminated_by, Ω
    using .ToySchemes: Ceiling

    scheme = TaylorT1(PNApproximation(0))
    ceiling = Ceiling(scheme, 3//10)
    pattern = (:warn, r"ended before the binary reached `Ωₗ`, by the\ncondition `ceiling`")
    @test_logs pattern orbital_evolution(at(1//5), ceiling)
    @test_logs orbital_evolution(at(1//5), ceiling; quiet=true)
    @test_logs orbital_evolution(at(1//5), scheme; Ωₗ=Ω(at(2//5)))

    pattern = (:warn, r"by the\ncondition `MaxIters`")
    trajectory = @test_logs pattern match_mode = :any orbital_evolution(
        at(1//5), scheme; maxiters=5
    )
    @test terminated_by(trajectory) == (forward=:MaxIters,)
end
