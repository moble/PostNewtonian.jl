# `check_reference`, the contract of a formula module, and the number type that it needs.

"""
    Strict(x)
    Strict(value::BigFloat, Val(:exact))

A number that refuses to be combined with a floating-point number, so that a formula
evaluated in it is known not to have rounded any number.

A `Strict` stores a `BigFloat`, and each of its operations performs the same operation of
`BigFloat`, so its values equal, exactly, those of a formula evaluated in `BigFloat`.  It is
made from, and combined with, an integer, a rational, or an irrational constant such as `π`.
A float of any kind, `BigFloat` included, can't be combined with it, so an expression that
combines the two raises an error.  The second form stores a `BigFloat` that the caller
knows to be exact, such as a number of a binary that is being checked.  A function without
a method for `Strict` raises an error, and methods are added as formulas need them.
"""
struct Strict <: Real
    value::BigFloat
    Strict(value::BigFloat, ::Val{:exact}) = new(value)
end

# The numbers that a `Strict` combines with, because their values are exact.
const Exactly = Union{Integer,Rational,AbstractIrrational}

Strict(x::Exactly) = Strict(BigFloat(x), Val(:exact))

# Base's rule for an irrational and another `Real` goes through `Float64`, so the rule with
# the irrational first is needed as well.
Base.promote_rule(::Type{Strict}, ::Type{<:Exactly}) = Strict
Base.promote_rule(::Type{<:AbstractIrrational}, ::Type{Strict}) = Strict

# A `Strict` is already as precise as it can be; Quaternionic's `exp` calls `float`.
Base.float(x::Strict) = x
Base.float(::Type{Strict}) = Strict

for operation ∈ (:+, :-, :*, :/, :^)
    @eval function Base.$operation(a::Strict, b::Strict)
        return Strict($operation(a.value, b.value), Val(:exact))
    end
end
Base.:^(a::Strict, n::Integer) = Strict(a.value^n, Val(:exact))
# Base raises a complex float to a whole power by squaring, and a `Complex{Strict}` would
# otherwise reach `z^Complex(n)`.
function Base.:^(z::Complex{Strict}, n::Integer)
    n ≥ 0 && return Base.power_by_squaring(z, n)
    return Base.power_by_squaring(inv(z), -n)
end
# Without this, the method above and Base's for a `Bool` would be ambiguous.
Base.:^(z::Complex{Strict}, n::Bool) = n ? z : one(z)
# A literal power, such as `a^-2`, is computed as `BigFloat` computes it.
function Base.literal_pow(::typeof(^), a::Strict, power::Val)
    return Strict(Base.literal_pow(^, a.value, power), Val(:exact))
end
for f ∈ (:-, :sqrt, :cbrt, :log, :exp, :sin, :cos, :abs)
    @eval Base.$f(a::Strict) = Strict($f(a.value), Val(:exact))
end
for comparison ∈ (:(==), :<, :<=, :isless)
    @eval Base.$comparison(a::Strict, b::Strict) = $comparison(a.value, b.value)
end
Base.isfinite(a::Strict) = isfinite(a.value)

Base.show(io::IO, a::Strict) = print(io, "Strict(", a.value, ")")

"""
    check_reference(reference, inside...; outside=(), ℓₘᵢₙ=2, ℓₘₐₓ=8)

A list of the ways in which the formula module `reference` fails its contract, which is
empty for a module that upholds it.

The test item that follows a reference module in `src/references` calls this, as in
`@test isempty(check_reference(reference, inside...; outside))`.  Each sample is a pair
`binary => approximation`.  The samples in `inside` are in the domain of the module, and
those in `outside` are not.  The approximation of a sample supplies, as an exact number, any
quantity that the formulas use and that doesn't have a formula yet, such as `r`.  Three
things are checked.

  - Every formula of the module evaluates to finite numbers of the binary's number type on
    each sample inside the domain.  A family's members are those written explicitly, and
    those of its general formula with `ℓₘᵢₙ ≤ ℓ ≤ ℓₘₐₓ` and `|m| ≤ ℓ`.  Members outside
    that range aren't evaluated, so a general formula that is used at higher `ℓ`, or
    below `ℓ = 2`, needs a call with that range as well.
  - Every formula raises [`IncompatibleBinary`](@ref) on each sample outside the domain,
    and `iscompatible` depends only on the types of each sample.
  - The values in `BigFloat` equal, exactly, those in a number type that cannot be combined
    with a floating-point number, so a formula that passes hasn't rounded any number.
    Each sample is converted to both by `map`, so parameters of your own type need a method
    of [`map_numbers`](@ref) if they store numbers.

A formula module inside `reference` may have a domain of its own, so it is checked by a call
of its own.  A module that doesn't define any formulas is reported.
"""
function check_reference(
    reference::Module,
    inside::Pair{<:Binary,<:Approximation}...;
    outside::Tuple{Vararg{Pair{<:Binary,<:Approximation}}}=(),
    ℓₘᵢₙ::Integer=2,
    ℓₘₐₓ::Integer=8,
)
    title = modulename(reference)
    isdefined(reference, :iscompatible) || return [
        "`$title` is not a formula module, because it doesn't define `iscompatible`."
    ]
    problems = String[]
    isempty(inside) && push!(
        problems,
        "`check_reference` was called without samples inside the domain of `$title`, " *
        "so its formulas were not evaluated.",
    )
    signatures = formula_signatures(reference)
    isempty(signatures) && push!(
        problems,
        "`$title` doesn't define any formulas, so `check_reference` didn't evaluate " *
        "anything.",
    )

    for (Q, general, B) ∈ signatures
        name = "$title.$(formula_name(Q))"
        isconcretetype(Q) ||
            length(Q.parameters) ≤ 2 ||
            push!(
                problems,
                "The general member of `$name` has $(length(Q.parameters)) indices, and " *
                "`check_reference` evaluates the members of families with one or two.",
            )
        Binary <: B ||
            any(sample -> sample.first isa B, inside) ||
            push!(
                problems,
                "`$name` is written for `$B`, and the samples don't include one of that " *
                "type.",
            )
    end

    found = Pair{Tuple,Vector{String}}[]
    for (i, (binary, approximation)) ∈ enumerate(inside)
        sample = "inside sample $i"
        isconstant(reference.iscompatible, typeof(binary), typeof(approximation)) ||
            push!(problems, nonconstant_sentence(title, sample))
        if !reference.iscompatible(binary, approximation)
            push!(
                problems,
                "Inside sample $i is outside the domain of `$title`, so its formulas " *
                "were not evaluated on it.",
            )
            continue
        end
        big_binary = map(big, binary)
        strict_binary = map(x -> Strict(BigFloat(x), Val(:exact)), binary)
        for q ∈ defined_quantities(signatures, typeof(binary); ℓₘᵢₙ, ℓₘₐₓ)
            name = "$title.$q"
            value = checked!(found, name, sample, q, binary, approximation)
            value === nothing && continue
            big_value = checked!(
                found, name, "$sample in `BigFloat`", q, big_binary, approximation
            )
            big_value === nothing && continue
            strict_value = evaluated(q, strict_binary, approximation)
            if !(strict_value isa Some)
                found!(found, name, strict_sentence, sample, first_line(strict_value))
            elseif !samevalues(something(strict_value), big_value)
                found!(found, name, differs_sentence, sample, nothing)
            end
        end
    end

    for (j, (binary, approximation)) ∈ enumerate(outside)
        sample = "outside sample $j"
        isconstant(reference.iscompatible, typeof(binary), typeof(approximation)) ||
            push!(problems, nonconstant_sentence(title, sample))
        if reference.iscompatible(binary, approximation)
            push!(problems, "Outside sample $j is inside the domain of `$title`.")
            continue
        end
        for q ∈ defined_quantities(signatures, typeof(binary); ℓₘᵢₙ, ℓₘₐₓ)
            result = evaluated(q, binary, approximation)
            if result isa Some
                found!(found, "$title.$q", returned_sentence, sample, nothing)
            elseif !(
                result isa IncompatibleBinary &&
                result.reference === reference &&
                result.quantity === nameof(q)
            )
                found!(
                    found,
                    "$title.$q",
                    unrefused_sentence,
                    sample,
                    (errorname(result), title),
                )
            end
        end
    end

    for ((sentence, sample, detail), names) ∈ found
        push!(problems, sentence(listed(names), length(names) > 1, sample, detail))
    end
    return problems
end

"""
    defined_quantities(reference, B; ℓₘᵢₙ=2, ℓₘₐₓ=8)

The quantities to which the formula module `reference` gives a formula for a binary of type
`B`, each once, in order of name, with the members of a family's general formula for
`ℓₘᵢₙ ≤ ℓ ≤ ℓₘₐₓ` and `|m| ≤ ℓ`.  These are the quantities that [`check_reference`](@ref)
evaluates.  A family whose members have more than two indices is left out.
"""
function defined_quantities(reference::Module, B::Type; ℓₘᵢₙ::Integer=2, ℓₘₐₓ::Integer=8)
    return defined_quantities(formula_signatures(reference), B; ℓₘᵢₙ, ℓₘₐₓ)
end
# The same from the signatures of the module's formulas, which `check_reference` finds once.
function defined_quantities(signatures::Vector, B::Type; ℓₘᵢₙ::Integer, ℓₘₐₓ::Integer)
    quantities = Quantity[]
    for (Q, general, binary_type) ∈ signatures
        B <: binary_type || continue
        if isconcretetype(Q)
            push!(quantities, Q.instance)
        elseif length(Q.parameters) ≤ 2
            W = Q.name.wrapper
            for indices ∈ index_range(length(Q.parameters), ℓₘᵢₙ, ℓₘₐₓ)
                W{indices...} <: general && push!(quantities, W{indices...}.instance)
            end
        end
    end
    by_name(q) = (nameof(q), Tuple(typeof(q).parameters))
    return sort!(unique!(quantities); by=by_name)
end

# The methods of `formula` that `reference` defines, each as the type of its quantity, that
# type with the variables of the method's `where` in place, and the type of its binary.
function formula_signatures(reference::Module)
    signatures = Tuple{Type,Type,Type}[]
    for m ∈ methods(formula)
        m.module === reference || continue
        Q, B = Base.unwrap_unionall(m.sig).parameters[2:3]
        push!(
            signatures, (Q, Base.rewrap_unionall(Q, m.sig), Base.rewrap_unionall(B, m.sig))
        )
    end
    return signatures
end

# The indices of the members of a family with one index, `ℓ`, or two, `ℓ` and `m`.
function index_range(N, ℓₘᵢₙ, ℓₘₐₓ)
    return N == 1 ? [(ℓ,) for ℓ ∈ ℓₘᵢₙ:ℓₘₐₓ] : [(ℓ, m) for ℓ ∈ ℓₘᵢₙ:ℓₘₐₓ for m ∈ (-ℓ):ℓ]
end

# How a sentence refers to the quantity of a formula: a quantity, or a member written out,
# as it is shown, and a general member by the name of its family, which any member gives.
function formula_name(Q::Type)
    isconcretetype(Q) && return string(Q.instance)
    return string(nameof(Q.name.wrapper{ntuple(zero, length(Q.parameters))...}.instance))
end

# The name of a formula module, after the formula modules that contain it, as in
# `Kidder1995.CircularOrbits`.
function modulename(reference::Module)
    parent = parentmodule(reference)
    nested = parent !== reference && isdefined(parent, :iscompatible)
    return nested ? "$(modulename(parent)).$(nameof(reference))" : string(nameof(reference))
end

# The value of `q` on a sample, as `Some`, or the error that it raised.
function evaluated(q, binary, approximation)
    try
        return Some(q(binary, approximation))
    catch error
        error isa InterruptException && rethrow()
        return error
    end
end

# The value of `q` on a sample inside the domain, or `nothing` after a problem is recorded.
function checked!(found, name, sample, q, binary, approximation)
    result = evaluated(q, binary, approximation)
    if result isa MissingVariable
        found!(found, name, missing_sentence, sample, result.quantity)
    elseif !(result isa Some)
        found!(
            found, name, raised_sentence, sample, (errorname(result), first_line(result))
        )
    elseif valuetype(something(result)) !== numbertype(binary)
        found!(
            found,
            name,
            type_sentence,
            sample,
            (valuetype(something(result)), numbertype(binary)),
        )
    elseif !allfinite(something(result))
        found!(found, name, finite_sentence, sample, nothing)
    else
        return something(result)
    end
    return nothing
end

# The number type of a value, or its type when `numbertype` doesn't have a method for it.
function valuetype(value)
    try
        return numbertype(value)
    catch error
        error isa ArgumentError || rethrow()
        return typeof(value)
    end
end

# Records that the formula `name` has the problem that `sentence` describes on a sample,
# beside the other formulas with the same problem on the same sample.
function found!(found, name, sentence, sample, detail)
    key = (sentence, sample, detail)
    i = findfirst(pair -> pair.first == key, found)
    i === nothing ? push!(found, key => [name]) : push!(found[i].second, name)
    return found
end

allfinite(x) = isfinite(x)
allfinite(x::AbstractArray) = all(allfinite, x)

# Whether a value in `Strict` equals, component by component, a value in `BigFloat`.
samevalues(strict, big) = false
samevalues(strict::Strict, big::BigFloat) = strict.value == big
function samevalues(strict::Complex, big::Complex)
    return samevalues(real(strict), real(big)) && samevalues(imag(strict), imag(big))
end
function samevalues(strict::AbstractQuaternion, big::AbstractQuaternion)
    return samevalues(components(strict), components(big))
end
function samevalues(strict::AbstractArray, big::AbstractArray)
    return size(strict) == size(big) && all(map(samevalues, strict, big))
end

# The name of the type of an error, with the module that raised an `IncompatibleBinary`.
errorname(error) = string(nameof(typeof(error)))
function errorname(error::IncompatibleBinary)
    return "IncompatibleBinary` from `$(modulename(error.reference))"
end

# The first line of the message of `error`, and the next as well when the first only
# introduces the error, as in `DomainError with -1.0:`, as the end of a sentence.
function first_line(error)
    lines = filter(!isempty, strip.(split(sprint(showerror, error), '\n')))
    isempty(lines) && return "(an error without a message)."
    line =
        length(lines) > 1 && endswith(lines[1], ':') ? "$(lines[1]) $(lines[2])" : lines[1]
    return endswith(line, r"[.!?]") ? line : "$line."
end

# The names of formulas in a sentence, as in "`A`, `B`, and `C`".
function listed(names)
    quoted = ["`$name`" for name ∈ names]
    length(quoted) ≤ 2 && return join(quoted, " and ")
    return join(quoted[1:(end - 1)], ", ") * ", and " * last(quoted)
end

function nonconstant_sentence(title, sample)
    return "The domain of `$title` depends on more than the types of $sample; see the " *
           "docstring of `@formulas`."
end

# The sentences of the problems of formulas, from the names of the formulas, whether there
# are more than one, the sample, and the details of the problem.
function missing_sentence(names, plural, sample, quantity)
    return "$names raised `MissingVariable` for `$quantity` on $sample; a quantity " *
           "without a formula is supplied by the approximation of a sample."
end
function raised_sentence(names, plural, sample, (type, line))
    return "$names raised `$type` on $sample: $line"
end
function type_sentence(names, plural, sample, (type, expected))
    return "$names $(plural ? "have" : "has") the number type `$type` on $sample, whose " *
           "number type is `$expected`."
end
function finite_sentence(names, plural, sample, detail)
    return "$names $(plural ? "are" : "is") not finite on $sample."
end
function strict_sentence(names, plural, sample, line)
    return "$names failed in the strict number type on $sample, so a formula rounds a " *
           "number, the approximation replaces a quantity by a float, or the strict type " *
           "lacks a function: $line"
end
function differs_sentence(names, plural, sample, detail)
    return "$names $(plural ? "differ" : "differs") between `BigFloat` and the strict " *
           "number type on $sample."
end
function returned_sentence(names, plural, sample, detail)
    return "$names returned a value on $sample."
end
function unrefused_sentence(names, plural, sample, (type, title))
    return "$names raised `$type` on $sample, where `IncompatibleBinary` from `$title` " *
           "is needed."
end
