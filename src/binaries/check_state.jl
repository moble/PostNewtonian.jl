# `required_variables` and `check_state`, the contract of a state type.

"""
    required_variables(trait)

A `Tuple` of the variables (given as their functions) that every state type with the given
trait is required to be capable of computing, either by storing the corresponding value or
by giving it a formula in the state's file.

The trait can be any of the ones returned by [`spin_trait`](@ref) and [`orbit_trait`](@ref),
and a trait requires what every wider trait requires.  Each spin trait requires the spins
[`χ⃗₁`](@ref) and [`χ⃗₂`](@ref), which a nonspinning state gives as zero.  Each orbit trait
requires the masses [`M₁`](@ref) and [`M₂`](@ref) and the frame rotor [`R`](@ref), and
`NoneccentricOrbit` adds [`v`](@ref) and [`Φ`](@ref).  These are the variables that the
vocabulary does not give formulas for, apart from those that an approximation supplies.  A
state with aligned spins, for example, may compute the rotor from the phase, where a state
with generic spins stores its components.
"""
function required_variables end
required_variables(::Type{<:GenericSpins}) = (χ⃗₁, χ⃗₂)
required_variables(::Type{<:AnyOrbit}) = (M₁, M₂, R)
required_variables(::Type{<:NoneccentricOrbit}) = (required_variables(AnyOrbit)..., v, Φ)

"""
    check_state(S)
    check_state(state)

A list of strings describing the ways in which the state type `S`, or the type of `state`,
fails the contract of a [`BinaryState`](@ref) — or an empty list for a type that satisfies
it.

Five things are checked: the traits and the predicates are constants when the code is
compiled; every variable that the traits require evaluates and is type-stable; every field
is a quantity of the state's [`vocabulary`](@ref), under its first name; the type survives a
change of number type, to `Float32` and to `BigFloat`, and the variables keep the new number
type; and a state of `Float64` is `isbits`, and its variables do not allocate.  The test
item beside the definition of a state type is `@test isempty(check_state(S))`.

The checks are made on a sample state of `Float64`.  `check_state(S)` makes it from a
random binary, `S(rand(Xoshiro(1), BBH))`, with a fixed seed, and reports the quantity that
cannot be evaluated on that binary, if there is one.  A state whose quantities a random
binary does not determine, such as an eccentric one, is checked on a sample that the caller
makes, as `check_state(state)`, with a state of `Float64`.
"""
function check_state(S::Type{<:BinaryState})
    problems = misnamed_fields(S)
    isempty(problems) || return problems

    # The sample state, made from a random binary, without which the other checks cannot
    # be made.
    draw = rand(Xoshiro(1), BBH)
    for (name, quantity) ∈ zip(fieldnames(S), stored_quantities(S))
        try
            quantity(draw)
        catch error
            push!(
                problems,
                "The quantity `$quantity` of the field `$name` raised " *
                "`$(nameof(typeof(error)))` on a random binary, so a sample state " *
                "of `$S` cannot be made from it; see the docstring of `check_state`.",
            )
        end
    end
    isempty(problems) || return problems
    state = try
        S(draw)
    catch error
        push!(
            problems,
            "A state of `$S` cannot be made from a random binary, " *
            "because the constructor raised `$(nameof(typeof(error)))`.",
        )
        return problems
    end
    return check_state(state)
end

function check_state(state::BinaryState)
    S = typeof(state)
    problems = misnamed_fields(S)
    binary = Binary(state)
    B = typeof(binary)

    # The traits and the predicates are known from the type.
    for f ∈ (spin_trait, orbit_trait, PREDICATES...)
        isconstant(f, B) ||
            push!(problems, "`$f` of `$S` is not a constant when the code is compiled.")
    end

    # Every variable that the traits require evaluates, is type-stable, and does not
    # allocate, on a state that is `isbits`.
    isbits(state) || push!(problems, "A state of `$(typeof(state))` is not `isbits`.")
    required = (required_variables(orbit_trait(B))..., required_variables(spin_trait(B))...)
    evaluated = Quantity[]
    for variable ∈ required
        try
            variable(binary)
        catch error
            unsupplied = error isa Union{MissingVariable,MissingApproximation}
            push!(
                problems,
                if unsupplied
                    "`$S` neither stores the variable `$variable` nor gives it a formula."
                else
                    "The variable `$variable` raised `$(nameof(typeof(error)))` " *
                    "on a sample state of `$S`."
                end,
            )
            continue
        end
        push!(evaluated, variable)
        isconcretetype(Core.Compiler.return_type(variable, Tuple{B})) || push!(
            problems,
            "The compiler cannot infer the type of the variable `$variable` " *
            "on a sample state of `$S`.",
        )
        bytes = allocations(variable, binary)
        bytes == 0 || push!(
            problems,
            "The variable `$variable` allocates $bytes bytes on a sample state of `$S`.",
        )
    end

    # A change of number type keeps the type of the state, and the variables follow it.
    for T ∈ (Float32, BigFloat)
        changed = map(T, state)
        if !(
            changed isa BinaryState &&
            Base.typename(typeof(changed)) === Base.typename(typeof(state)) &&
            eltype(changed) === T
        )
            push!(
                problems,
                "A change of the number type of a state of `$S` to `$T` " *
                "gave the type `$(typeof(changed))`; " *
                "see the docstring of `BinaryState`.",
            )
            continue
        end
        for variable ∈ evaluated
            numbertype(variable(changed)) === T || push!(
                problems,
                "On a state of `$S` in `$T`, " *
                "the variable `$variable` does not have the number type `$T`.",
            )
        end
    end

    return problems
end

# A sentence for each field of `S` that is not a quantity of its vocabulary.
function misnamed_fields(S)
    return [
        "The field `$name` of `$S` is not a quantity of `$(vocabulary(S))`, " *
        "so formulas cannot read it." for
        (name, q) ∈ zip(fieldnames(S), stored_quantities(S)) if q === nothing
    ]
end

# Whether the value of `f(x)` is known from the type `T` of `x` when the code is compiled.
isconstant(f, T) = isconcretetype(Core.Compiler.return_type(Val ∘ f, Tuple{T}))

# The bytes that a call of `q` allocates on `binary`, after a first call that compiles it.
# The value is kept, because the compiler might otherwise remove an unused allocation.
function allocations(q::Q, binary::B) where {Q,B}
    Base.donotdelete(q(binary))
    return @allocated begin
        Base.donotdelete(q(binary))
    end
end
