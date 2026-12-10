# `orbital_evolution`, which evolves a binary under a scheme.

# The keywords that choose what the solver saves, which are refused, because a trajectory is
# the whole of the solver's output.
const SAVING_KEYWORDS = (
    :saveat, :save_everystep, :save_idxs, :save_start, :save_end, :save_on, :dense
)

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

The inputs are checked once, before the solver starts: the conditions of the scheme hold for
`binary`, its tangent is finite, and `Ωₗ` is above the frequency of `binary`.  A keyword of
the solver passes through, such as `alg`, `reltol`, `abstol`, or a `callback` of the
caller's, which acts beside those of the evolution.  The keywords that choose what the
solver saves are refused, because a trajectory is the whole of the solver's output.  The
solver is `Vern9(lazy=false)` by default.  For the number type `T` of the binary and its
total mass `M`, the relative tolerance is `ϵ = eps(T)^(11/16)` by default, the absolute
tolerance of each stored number is `ϵ` times the power of `M` in its unit, the first step is
a hundredth of an orbit, and the smallest step is `√eps(T) M`.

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
    refused = filter(∈(SAVING_KEYWORDS), keys(solver_keywords))
    isempty(refused) || throw(
        ArgumentError(
            "\nA trajectory is the whole of the solver's output, so the\n" *
            "keywords that choose what the solver saves are refused.\n" *
            "Got `$(join(refused, "`, `"))`.\n" *
            "See the docstring of `orbital_evolution`.",
        ),
    )

    # The inputs are checked once, before the solver starts.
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
    failed === nothing || throw(
        ArgumentError(
            "\nA condition of the scheme is not positive for the binary,\n" *
            "so the binary cannot be evolved.\n" *
            "Condition: `$failed = $(conditions[failed])`\n" *
            "See the docstring of `termination`.",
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
    solution = solve(problem; merge(keywords, (; callback))...)
    ended = condition_that_ended(solution, record)
    trajectory = Trajectory(scheme, binary.parameters, Solved(solution, ended))

    if !quiet && ended !== :Ωₗ
        warning =
            "The evolution ended before the binary reached `Ωₗ`, by the\n" *
            "condition `$ended`, at `v = $(v(trajectory[end]))`.\n" *
            "See the docstring of `terminated_by`."
        @warn warning
    end
    return trajectory
end
