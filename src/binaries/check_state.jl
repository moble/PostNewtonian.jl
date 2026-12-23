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
    sample_value(q)

The value of the quantity `q` in the sample state on which [`check_state`](@ref) makes its
checks.

The values describe one binary, of unequal masses whose spins along `ℓ̂` have opposite
signs, late in its inspiral: `M₁ = 0.6`, `M₂ = 0.4`, `χ₁ˡ = 0.3`, `χ₂ˡ = -0.2`, `v = 0.25`,
and `Φ = 1.0`.  A quantity that a new state stores needs a method, as in
`PostNewtonian.sample_value(::typeof(q)) = 0.5`.
"""
function sample_value end
sample_value(::typeof(M₁)) = 0.6
sample_value(::typeof(M₂)) = 0.4
sample_value(::typeof(χ₁ˡ)) = 0.3
sample_value(::typeof(χ₂ˡ)) = -0.2
sample_value(::typeof(v)) = 0.25
sample_value(::typeof(Φ)) = 1.0

"""
    check_state(S)

A list of strings describing the ways in which the state type `S` fails the contract of a
[`BinaryState`](@ref) — or an empty list for a type that satisfies it.

Five things are checked: the traits and the predicates are constants when the code is
compiled; every variable that the traits require evaluates and is type-stable; every field
is a quantity of the state's [`vocabulary`](@ref), under its first name; the type survives a
change of number type, to `Float32` and to `BigFloat`, and the variables keep the new number
type; and a state of `Float64` is `isbits`, and its variables do not allocate.  The test
item beside the definition of a state type is `@test isempty(check_state(S))`.

The checks are made on a sample state of `Float64`, whose fields have the values that
[`sample_value`](@ref) gives for their quantities.  A field without a sample value is
reported, and a method of `sample_value` must then be written for its quantity.
"""
function check_state(S::Type{<:BinaryState})
    problems = String[]

    # Every field is a quantity of the vocabulary, under its first name, and `nothing`
    # stands for a field that is not.
    vocabulary_module = vocabulary(S)
    quantities = map(fieldnames(S)) do name
        q = if isdefined(vocabulary_module, name)
            getglobal(vocabulary_module, name)
        else
            nothing
        end
        (q isa Quantity && nameof(q) === name && parentmodule(q) === vocabulary_module) &&
            return q
        push!(
            problems,
            "The field `$name` of `$S` is not a quantity of `$vocabulary_module`, " *
            "so formulas cannot read it.",
        )
        return nothing
    end

    # The sample state, without which the other checks cannot be made.
    unsampled = [
        name for (name, q) ∈ zip(fieldnames(S), quantities) if !applicable(sample_value, q)
    ]
    if !isempty(unsampled)
        fields = join(("`$name`" for name ∈ unsampled), ", ")
        push!(problems, "Sample values are not known for the fields $fields of `$S`.")
        return problems
    end
    state = try
        S(map(sample_value, quantities)...)
    catch error
        push!(
            problems,
            "A state of `$S` cannot be made from the sample values, " *
            "because the constructor raised `$(nameof(typeof(error)))`.",
        )
        return problems
    end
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
