# `orbital_evolution`, which evolves a binary under a scheme.

# The keywords that would save only part of each state, or no state at all, which are
# refused, because each step of a trajectory is a whole state.
const REFUSED_KEYWORDS = (:save_idxs, :save_on)

"""
    orbital_evolution(binary, scheme; Ωₑ, Ωₗ, quiet, solver_keywords...)
    orbital_evolution(binary; keywords...)
    orbital_evolution(M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ; keywords...)

Evolve `binary` under `scheme`, and return a [`Trajectory`](@ref).

The evolution runs forward from the binary to the latest frequency, `Ωₗ`, which is the
frequency at `v = 1` unless it is given.  It may end sooner: when one of the conditions of
[`termination`](@ref) fails, when a step of the solver becomes too small or a number is no
longer finite, or when the time reaches four times the Newtonian estimate of the time to
merger.  If the earliest frequency `Ωₑ` is given, the same binary is also evolved backward
in time until its frequency falls to `Ωₑ`, under the same conditions, or until the time
reaches minus four times the Newtonian estimate of the time to merger at `Ωₑ`.
[`terminated_by`](@ref) names the condition that ended each direction.  An evolution that
ends for any reason but the frequency at which it was asked to end logs a warning, unless
`quiet` is true, and so does one that starts inside the range of frequencies in which a
binary that is [`isupdown`](@ref) is unstable to precession, between [`Ω_ud₊`](@ref) and
[`Ω_ud₋`](@ref).

Under the schemes of the [`TaylorT`](@ref PostNewtonian.TaylorT) family, only a binary of
two black holes can be evolved so far, because the absorption at the horizons is in every
one of them, and the package has its rates only for such a binary.  A binary with a neutron
star raises an `ArgumentError`.

The inputs are checked once, before the solver starts: the [`validity`](@ref) of `binary`
holds, its `v` is positive, its tangent is finite, the other conditions of the scheme hold,
`Ωₗ` is above the frequency of `binary`, and `Ωₑ`, if it is given, is positive and below it.
Other keywords pass through to the solver, and to both solvers in an evolution in both
directions, such as `alg`, `reltol`, `abstol`, or a `callback` of the caller's; of the times
in a vector `saveat`, each solver saves those that its evolution covers.  The trajectory
stores the solver's output with its dense output, [`Solved`](@ref), unless `saveat` is given
or `save_everystep` or `dense` is false; it is then a set of steps, [`Sampled`](@ref).  With
`saveat`, or with `save_everystep` false, the solver's dense output is wrong between the
saved times, so `dense=true` is rejected if either one is given.  `save_idxs` and `save_on`
are refused, because each step of a trajectory is a whole state.  `tspan` is refused too,
because each direction has the span given above; an [`ODEProblem`](@ref) can be solved over
any other.  The solver is `Vern9(lazy=false)` by default.  For the number type `T` of the
binary and its total mass `M`, the relative tolerance is `ϵ = eps(T)^(11/16)` by default,
the absolute tolerance of each stored number is `ϵ` times the power of `M` in its unit, the
first step is a hundredth of an orbit, and the smallest step is `√eps(T) M`.  In `BigFloat`,
an evolution at the default tolerances takes millions of steps, and doesn't finish in any
practical time, so give looser ones, such as `reltol=1e-20` and `abstol=1e-20`.  It then
takes hundreds of steps for spins along the orbital axis, and thousands for spins that
precess.

The second form uses the default scheme with its documented default approximation.  The
third is the form of earlier versions of this package: it builds the binary from the masses,
the spins, and the initial frequency, and the scheme from the keywords, and calls the first.
Neither is written yet.
"""
function orbital_evolution(
    binary::Binary,
    scheme::Scheme;
    Ωₗ=default_Ωₗ(binary),
    Ωₑ=nothing,
    quiet=false,
    solver_keywords...,
)
    refused = filter(∈(REFUSED_KEYWORDS), keys(solver_keywords))
    isempty(refused) || throw(
        ArgumentError(
            "\nEach step of a trajectory is a whole state, so the\n" *
            "keywords that would save only part of each state, or no\n" *
            "state at all, are refused.\n" *
            "Got `$(join(refused, "`, `"))`.\n" *
            "See the docstring of `orbital_evolution`.",
        ),
    )
    haskey(solver_keywords, :tspan) && throw(
        ArgumentError(
            "\nThe span of time is not a keyword of `orbital_evolution`,\n" *
            "because each direction has a span of its own.  The problem\n" *
            "`ODEProblem(binary, scheme, tspan)` can be solved over any\n" *
            "other span.\n" *
            "Got `tspan = $(solver_keywords[:tspan])`.\n" *
            "See the docstring of `orbital_evolution`.",
        ),
    )

    # With `saveat`, or with `save_everystep` false, the solver's dense output is wrong
    # between the saved times, so with those, or with `dense` false, the trajectory is a set
    # of steps.
    sampled =
        !isempty(get(solver_keywords, :saveat, ())) ||
        get(solver_keywords, :save_everystep, true) === false ||
        get(solver_keywords, :dense, true) === false
    if sampled && get(solver_keywords, :dense, false) === true
        throw(
            ArgumentError(
                "\nWith `saveat`, or with `save_everystep` false, the solver's\n" *
                "dense output is wrong between the saved times, so\n" *
                "`dense = true` cannot be given with them.\n" *
                "See the docstring of `orbital_evolution`.",
            ),
        )
    end

    # The inputs are checked once, before the solver starts.  The validity of the binary and
    # the sign of `v` come first, because a formula may not be defined for a spin above 1 or
    # for a negative `v`.
    conditions = (; validity(binary)..., v=v(binary))
    failed = first_failed(conditions)
    if failed === nothing
        rates = tangent(binary, scheme)
        all(isfinite, rates) || throw(
            ArgumentError(
                "\nThe tangent of the scheme at the binary has numbers that\n" *
                "are not finite, so the binary cannot be evolved.\n" *
                "Tangent: `$rates`\n" *
                "See the docstring of `orbital_evolution`.",
            ),
        )
        conditions = termination(binary, rates, scheme)
        failed = first_failed(conditions)
    end
    failed === nothing || throw(
        ArgumentError(
            "\nA condition of the evolution is not positive for the binary,\n" *
            "so the binary cannot be evolved.\n" *
            "Condition: `$failed = $(conditions[failed])`\n" *
            "See the docstring of `orbital_evolution`.",
        ),
    )
    Ωᵢ = Ω(binary, approximation(scheme))
    Ωₗ > Ωᵢ || throw(
        ArgumentError(
            "\nThe latest frequency `Ωₗ` is not above the frequency of\n" *
            "the binary, so a forward evolution cannot end there.\n" *
            "Got `Ωₗ = $Ωₗ`, where `Ω = $Ωᵢ`.\n" *
            "See the docstring of `orbital_evolution`.",
        ),
    )

    Ωₑ === nothing ||
        0 < Ωₑ < Ωᵢ ||
        throw(
            ArgumentError(
                "\nThe earliest frequency `Ωₑ` is not positive and below the\n" *
                "frequency of the binary, so a backward evolution cannot end\n" *
                "there.\n" *
                "Got `Ωₑ = $Ωₑ`, where `Ω = $Ωᵢ`.\n" *
                "See the docstring of `orbital_evolution`.",
            ),
        )

    if !quiet && isupdown(binary) && Ω_ud₊(binary) < Ωᵢ < Ω_ud₋(binary)
        warning =
            "The binary is up–down, and its frequency lies in the range\n" *
            "`Ω_ud₊ < Ω < Ω_ud₋` in which such a binary is unstable to\n" *
            "precession.\n" *
            "Range: `$(Ω_ud₊(binary)) < $Ωᵢ < $(Ω_ud₋(binary))`\n" *
            "See the docstring of `Ω_ud₊`."
        @warn warning
    end

    keywords = merge(merge(solver_defaults(binary), solver_keywords), (; dense=!sampled))
    forward, ended, last_binary = evolved(
        binary, scheme, default_tspan(binary), :Ωₗ => Ωₗ, keywords
    )
    if Ωₑ === nothing
        backward, terminated_by = nothing, (; forward=ended)
    else
        backward, ended_backward, first_binary = evolved(
            binary, scheme, default_tspan(binary, Ωₑ), :Ωₑ => Ωₑ, keywords
        )
        terminated_by = (; backward=ended_backward, forward=ended)
    end
    solved = Solved(forward, backward, terminated_by)
    storage = sampled ? Sampled(times(solved), states(solved), terminated_by) : solved
    trajectory = Trajectory(scheme, binary.parameters, storage)

    if !quiet && ended !== :Ωₗ
        warning =
            "The evolution ended before the binary reached `Ωₗ`, by the\n" *
            "condition `$ended`, at `v = $(v(last_binary))`.\n" *
            "See the docstring of `terminated_by`."
        @warn warning
    end
    if !quiet && backward !== nothing && terminated_by.backward !== :Ωₑ
        warning =
            "The backward evolution ended before the binary reached\n" *
            "`Ωₑ`, by the condition `$(terminated_by.backward)`, at\n" *
            "`v = $(v(first_binary))`.\n" *
            "See the docstring of `terminated_by`."
        @warn warning
    end
    return trajectory
end

# The solution of the problem of evolving `binary` over `tspan` until the frequency reaches
# the target, the name of the condition that ended it, and the binary where it ended, which
# the solver doesn't save if it was asked to save other times.
function evolved(binary, scheme, tspan, (name, target), keywords)
    callback, record = evolution_callbacks(binary, scheme, name => target, keywords.dtmin)
    if haskey(keywords, :callback)
        callback = CallbackSet(callback, keywords.callback)
    end
    problem = ODEProblem(binary, scheme, tspan)
    integrator = init(problem; merge(keywords, (; callback))...)
    solution = solve!(integrator)
    where_ended = Binary(integrator.u, binary.parameters)
    return solution, condition_that_ended(solution, record), where_ended
end
