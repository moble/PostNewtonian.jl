# `Scheme`, a way of turning the formulas into the rate of change of a binary, and
# `check_scheme`, the contract of a scheme.

"""
    Scheme

A way of turning the formulas into the rate of change of a binary.

A scheme holds an [`Approximation`](@ref), and with it the interpretation of the numbers of
a [`Binary`](@ref).  It does not refer to the ODE solver.  A new scheme should supply three
functions and a test:

  - [`approximation`](@ref)`(scheme)`.
  - [`tangent`](@ref)`(binary, scheme)`.
  - [`termination`](@ref)`(binary, tangent, scheme)`.
  - A test item beside its definition that calls [`check_scheme`](@ref) with a scheme of
    the new type and sample binaries.
"""
abstract type Scheme end

"""
    tangent(binary, scheme)
    tangent(binary, q => rate, …)

The rate of change of each number that the state of `binary` stores, under `scheme`.

It is returned in the layout of the state, because the solver adds it to one, so its field
`v` is the rate of change of `v`, and so on.  With the second form, the tangent of a scheme
can be written without reference to the fields of a state: each pair gives the rate of
change of a quantity that the state stores, as in `v => v̇`, or of one that it assembles
from the numbers that it stores, as [`Quasispherical`](@ref PostNewtonian.Quasispherical)
assembles [`χ⃗₁`](@ref) and [`R`](@ref), and every stored number that is not named is
constant.  [`stored_rates`](@ref) turns the pairs into rates of the stored numbers.  At
least one pair is needed.
"""
function tangent end

function tangent(
    binary::Binary{S}, first_pair::Pair{<:Quantity}, more::Pair{<:Quantity}...
) where {S}
    pairs = stored_rates(binary, first_pair, more...)
    if !all(map(pair -> isstored(pair.first, S), pairs))
        q = first(pair.first for pair ∈ pairs if !isstored(pair.first, S))
        throw(
            ArgumentError(
                "\nA tangent gives the rates of change of quantities that the\n" *
                "state of the binary stores or assembles, and this state\n" *
                "does neither for a quantity that is named.\n" *
                "Quantity: `$q`\n" *
                "State: `$S`\n" *
                "See the docstring of `tangent`.",
            ),
        )
    end
    T = promote_type(eltype(S), map(typeof ∘ last, pairs)...)
    numbers = ntuple(i -> named_rate(fieldname(S, i), T, pairs...), Val(fieldcount(S)))
    return StaticArrays.similar_type(S, T)(numbers)
end

# The rate that the pairs give for the field `name` of a state, or zero if it is not named.
named_rate(name, ::Type{T}) where {T} = zero(T)
function named_rate(name, ::Type{T}, pair, rest...) where {T}
    return if nameof(pair.first) === name
        convert(T, pair.second)
    else
        named_rate(name, T, rest...)
    end
end

"""
    termination(binary, tangent, scheme)

Named numbers, each of which is positive while the evolution of `binary` under `scheme` may
continue.

They are checked after each step, with the [`tangent`](@ref) that the solver already has,
and the name of the one that ends an evolution is what [`terminated_by`](@ref) reports.  A
scheme includes the conditions that any binary must satisfy, such as positive masses, and
adds its own.
"""
function termination end

"""
    scheme(trajectory)
    scheme(waveform)

The [`Scheme`](@ref) under which a trajectory evolved.
"""
function scheme end

"""
    check_scheme(scheme, samples...)

A list of the ways in which `scheme` fails the contract of a [`Scheme`](@ref), which is
empty for a scheme that upholds it.

The test item beside the definition of a scheme type calls this with a scheme of that type
and sample binaries, as in `@test isempty(check_scheme(scheme, samples...))`.  A scheme is
needed, and not only its type, because the approximation is stored in the scheme, and the
samples are needed because the tangent of a scheme is written only for some kinds of state.
Four things are checked: the approximation of the scheme is an [`Approximation`](@ref); on
each sample, the [`tangent`](@ref) has the type of the state, and its numbers are finite;
the compiler can infer that type; and [`termination`](@ref) gives named numbers, among which
are those of [`validity`](@ref).
"""
function check_scheme(scheme::Scheme, samples::Binary...)
    problems = String[]
    S = typeof(scheme)
    name = nameof(S)

    try
        approximation(scheme) isa Approximation || push!(
            problems,
            "The approximation of a scheme of `$name` is not an `Approximation`.",
        )
    catch error
        push!(
            problems,
            "`approximation` raised `$(nameof(typeof(error)))` on a scheme of `$name`.",
        )
    end

    isempty(samples) && push!(
        problems,
        "`check_scheme` was called without sample binaries, so the tangent and the " *
        "termination of `$name` were not checked.",
    )
    for binary ∈ samples
        state = binary.state
        State = typeof(state)

        # The tangent has the layout of the state, and the compiler can infer it.
        rates = try
            tangent(binary, scheme)
        catch error
            push!(
                problems,
                "The tangent of `$name` raised `$(nameof(typeof(error)))` " *
                "on a sample of `$State`.",
            )
            continue
        end
        if typeof(rates) !== State
            push!(
                problems,
                "The tangent of `$name` on a sample of `$State` has the type " *
                "`$(typeof(rates))`; see the docstring of `tangent`.",
            )
            continue
        end
        all(isfinite, rates) || push!(
            problems,
            "The tangent of `$name` on a sample of `$State` has numbers " *
            "that are not finite.",
        )
        isconcretetype(Core.Compiler.return_type(tangent, Tuple{typeof(binary),S})) ||
            push!(
                problems,
                "The compiler cannot infer the type of the tangent of `$name` " *
                "on a sample of `$State`.",
            )

        # The termination gives named numbers, the validity of the binary among them.
        conditions = try
            termination(binary, rates, scheme)
        catch error
            push!(
                problems,
                "The termination of `$name` raised `$(nameof(typeof(error)))` " *
                "on a sample of `$State`.",
            )
            continue
        end
        if !(conditions isa NamedTuple && all(condition -> condition isa Real, conditions))
            push!(
                problems,
                "The termination of `$name` on a sample of `$State` gave " *
                "`$(typeof(conditions))`, where named numbers are needed.",
            )
        elseif !(keys(validity(binary)) ⊆ keys(conditions))
            push!(
                problems,
                "The termination of `$name` on a sample of `$State` does not include " *
                "the conditions of `validity`; see the docstring of `termination`.",
            )
        end
    end

    return problems
end
