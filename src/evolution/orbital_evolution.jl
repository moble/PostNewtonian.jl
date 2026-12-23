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
merger.  [`terminated_by`](@ref) names the condition that ended it.  An evolution that ends
for any reason but the latest frequency logs a warning, unless `quiet` is true.  An
evolution backward in time, to the earliest frequency `Ωₑ`, is not written yet, so giving
`Ωₑ` raises an error.

Under the schemes of the [`TaylorT`](@ref PostNewtonian.TaylorT) family, only a binary of
two black holes can be evolved so far, because the absorption at the horizons is in every
one of them, and the package has its rates only for such a binary.  A binary with a neutron
star raises an `ArgumentError`.

The inputs are checked once, before the solver starts: the [`validity`](@ref) of `binary`
holds, its `v` is positive, its tangent is finite, the other conditions of the scheme hold,
and `Ωₗ` is above the frequency of `binary`.  Other keywords pass through to the solver,
such as `alg`, `reltol`, `abstol`, or a `callback` of the caller's.  The trajectory stores
the solver's output with its dense output, [`Solved`](@ref), unless `saveat` is given or
`save_everystep` or `dense` is false; it is then a set of steps, [`Sampled`](@ref).  With
`saveat`, or with `save_everystep` false, the solver's dense output is wrong between the
saved times, so `dense=true` is rejected if either one is given.  `save_idxs` and `save_on`
are refused, because each step of a trajectory is a whole state.  The solver is
`Vern9(lazy=false)` by default.  For the number type `T` of the binary and its total mass
`M`, the relative tolerance is `ϵ = eps(T)^(11/16)` by default, the absolute tolerance of
each stored number is `ϵ` times the power of `M` in its unit, the first step is a hundredth
of an orbit, and the smallest step is `√eps(T) M`.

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
    Ωₑ === nothing || throw(
        ArgumentError(
            "\nAn evolution backward in time, to the earliest frequency\n" *
            "`Ωₑ`, is not written yet, so `Ωₑ` cannot be given.\n" *
            "See the docstring of `orbital_evolution`.",
        ),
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

    keywords = merge(solver_defaults(binary), solver_keywords)
    callback, record = evolution_callbacks(binary, scheme, Ωₗ, keywords.dtmin)
    if haskey(keywords, :callback)
        callback = CallbackSet(callback, keywords.callback)
    end
    problem = ODEProblem(binary, scheme, default_tspan(binary))
    solution = solve(problem; merge(keywords, (; callback, dense=!sampled))...)
    ended = condition_that_ended(solution, record)
    storage = if sampled
        Sampled(solution.t, solution.u, (; forward=ended))
    else
        Solved(solution, nothing, (; forward=ended))
    end
    trajectory = Trajectory(scheme, binary.parameters, storage)

    if !quiet && ended !== :Ωₗ
        warning =
            "The evolution ended before the binary reached `Ωₗ`, by the\n" *
            "condition `$ended`, at `v = $(v(trajectory[end]))`.\n" *
            "See the docstring of `terminated_by`."
        @warn warning
    end
    return trajectory
end
