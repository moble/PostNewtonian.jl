# The quantities and the rule that gives a quantity its value.

"""
    Quantity <: Function

The abstract type of every quantity: an object that stands for one physical quantity, such
as `ν`, `x`, or `ℱ`, and is called as a function of a binary — and possibly approximation.

There are two kinds.  The value of a [`Variable`](@ref) does not depend on where any series
is truncated, and the value of a [`PNExpression`](@ref) does.  A quantity is the sole
instance of a type of its own, made by [`@variable`](@ref) or [`@pn_expression`](@ref), or
it is made from other quantities, as a [`Derivative`](@ref) is.

Every quantity `q` is called in the same ways.

  - `q(binary, approximation)` gives its value, and every quantity can be called in this
    way.  `q(binary)` is acceptable whenever the approximation is not needed, but it raises
    [`MissingApproximation`](@ref) otherwise.
  - `q(state)` and `q(state, approximation)` take a state by itself as a binary of which
    nothing else is known.
  - `q(trajectory)` gives its value at each step of a trajectory, and `q(waveform)` at each
    of the times of a waveform, under the approximation that the trajectory retains.  No
    other approximation can be given.  To evaluate each binary under another, broadcast over
    the trajectory, as in `q.(trajectory, approximation)`.
  - A tuple, a named tuple, or an array of quantities is called as one, and gives the
    collection of what each of them gives.

The value of a quantity on a binary is determined by the following rules, in order:

 1. If the binary stores a value for the quantity in its state, that value is the answer.
 2. Otherwise, if the binary stores a value for the quantity in its parameters, that value
    is the answer.
 3. Otherwise, if the approximation has a replacement for the quantity, that replacement is
    the answer.  Any quantity may be replaced, a variable as well as a PN expression.
 4. Otherwise the formula of the quantity is evaluated: the one written for this kind of
    binary if there is one, and the general one if not.
 5. Where none of these applies, the call raises [`MissingVariable`](@ref).

*However*, if the quantity is only defined in a reference module — rather than the shared
vocabulary, `PNVariables` — and a binary happens to store a value with the same name, that
value is *not* taken directly from the binary.  The reason is that the reference module may
use a different definition of the quantity than the shared vocabulary.
"""
abstract type Quantity <: Function end

"""
    Variable <: Quantity

A quantity whose value does not depend on where any series is truncated, such as `ν` or
`x`.

The value is a number that the binary stores, that an approximation supplies, or that a
formula gives from other variables.  A variable is defined with [`@variable`](@ref) and
called as `ν(binary)`.  One that an approximation supplies, such as a coefficient that a
paper leaves open, is called as `a₆ᶜ¹(binary, approximation)`.  The formula of a variable
may name only other variables — no PN expressions — so that its value is independent of
every order.
"""
abstract type Variable <: Quantity end

"""
    PNExpansionVariable{N} <: Variable

A variable that stands for a quantity with the power `N` of `1/c` in it.

Orders are counted by powers of `1/c`.  Inside [`@pn_expansion`](@ref), a variable of this
type is counted as its value over `c^N`, so `v`, which has `N = 1`, is counted as `v/c`, and
`x`, which has `N = 2`, as `x/c^2`.  The variable `c` itself has `N = -1` and the value 1.
Everywhere else, such a variable is an ordinary number.  A module declares an expansion
variable of its own in the same way, as in `@variable ε::PNExpansionVariable{1} = 1`.
"""
abstract type PNExpansionVariable{N} <: Variable end

"""
    PNExpression <: Quantity

A quantity whose value depends on where a series is truncated: a truncated series, or
anything computed from one.

A PN expression is defined with [`@pn_expression`](@ref).  Its value is given by the call
`ℱ(binary, approximation)`, and its series by `expansion(ℱ, binary, approximation)`, as
described in [`expansion`](@ref).  It can also be called without an approximation, as
`ℱ(binary)`, when its value does not depend on one, just as a variable can.  That is the
case when the binary stores the value, or when its formula does not use anything from an
approximation, such as an order or a convention.  Any other call without an approximation
raises [`MissingApproximation`](@ref), because the package does not assume one.
"""
abstract type PNExpression <: Quantity end

# Every quantity is called in the same ways.  A state by itself is a binary without
# parameters, and a call without an approximation is a call with `NoApproximation`.
@inline function (q::Quantity)(binary::Binary, approximation::Approximation)
    return value(q, binary, approximation, sum)
end
@inline (q::Quantity)(binary::Binary) = q(binary, NoApproximation(q))
@inline (q::Quantity)(state::BinaryState, context...) = q(Binary(state), context...)

"""
    NoApproximation(q)

Stand-in for an approximation when the quantity `q` is called without one, as in
`q(binary)`.

It does not replace any quantity, so a quantity that the binary stores, or that a formula
gives from such quantities, has its correct value.  Asking it for anything else, such as an
order, raises [`MissingApproximation`](@ref) with the name of `q`.
"""
struct NoApproximation{Q<:Quantity} <: Approximation
    quantity::Q
end

replacements(::NoApproximation) = ()
for part ∈ (:orders, :coordinates, :spin_variables, :incomplete)
    @eval $part(none::NoApproximation) = throw(MissingApproximation(Symbol(none.quantity)))
end

# The rule that gives a quantity its value, in the order of the docstring of `Quantity`.
# `reducer` is applied to the series of each `@pn_expansion` of a formula: `sum` for the
# value of the quantity, and `LinearSeries` for its series.
@inline function value(
    q::Quantity, binary::Binary, approximation::Approximation, reducer::R
) where {R}
    held = stored(q, binary)
    replaced = replacement(approximation, q)
    if held !== nothing
        replaced === nothing || throw(
            ArgumentError(
                "\nThe binary stores `$q`, so the approximation cannot\n" *
                "replace it, because the two would contradict each other.\n" *
                "See the docstring of `Quantity`, and \"How a formula is\n" *
                "evaluated\" in the Design section of the documentation.",
            ),
        )
        return held
    end
    result = if replaced !== nothing
        substituted(replaced, q, binary, approximation, reducer)
    else
        formulated(q, binary, approximation, reducer)
    end
    return PNBase.inexact(numbertype(binary), result)
end

"""
    vocabulary(S)

The module whose quantities the fields of the state type `S` store, which is `PNVariables`
unless `S` declares another.

A field of a state, or of the parameters of a binary, stores the quantity of the field's
name in this module.  It does not store any other quantity of that name, because a paper's
module may use the name for a quantity that it defines differently.  For a state type whose
fields are the quantities of another module, define a method, as in
`vocabulary(::Type{<:MyState}) = MyVariables`.  The argument may also be a [`Binary`](@ref)
or its type.
"""
function vocabulary end
vocabulary(::Type{<:Binary{S}}) where {S} = vocabulary(S)
vocabulary(binary::Binary) = vocabulary(typeof(binary))

# The value that a binary stores for a quantity, in its state or in its parameters, or
# `nothing`.  The quantity is found by its name and its module, which the compiler reads
# from its type, and a member of a family is never stored.
@inline function stored(q::Quantity, binary::Binary{S,P}) where {S,P}
    name = nameof(q)
    isempty(typeof(q).parameters) || return nothing
    isstored(q, S) && return getfield(binary.state, name)
    if parentmodule(q) === vocabulary(S) && hasfield(P, name)
        return getfield(binary.parameters, name)
    end
    return nothing
end

# Whether a field of the state type `S` stores the quantity `q`.
isstored(q, S) = parentmodule(q) === vocabulary(S) && hasfield(S, nameof(q))

"""
    stored_rates(binary, q => rate)
    stored_rates(binary, pairs...)

The rates of change of the numbers that the state of `binary` stores, as a tuple of pairs
such as `v => v̇`, from the rate of change of the quantity `q`.

For a quantity that the state stores, this is the pair itself.  A state may instead assemble
a quantity from several of its numbers, as
[`Quasispherical`](@ref PostNewtonian.Quasispherical) assembles [`χ⃗₁`](@ref) from three
components.  Such a state adds a method in its own file that turns the rate of the quantity
into the rates of those numbers, so that the [`tangent`](@ref) of a scheme can be written
without reference to them.  With several pairs, the tuples are joined.
"""
function stored_rates end
stored_rates(binary) = ()
stored_rates(binary, pair::Pair) = (pair,)
function stored_rates(binary, pair::Pair, more::Pair...)
    return (stored_rates(binary, pair)..., stored_rates(binary, more...)...)
end

"""
    stored_quantities(S)

The quantities that the fields of the state type `S` store, as a tuple in the order of the
fields, with `nothing` for a field whose name is not the first name of a quantity of the
state's [`vocabulary`](@ref).

A field named by the ASCII spelling of a quantity, such as `Phi`, does not store `Φ`,
because formulas read a field by the first name of its quantity.
"""
function stored_quantities(S::Type{<:BinaryState})
    return map(name -> stored_quantity(vocabulary(S), name), fieldnames(S))
end

# The quantity of the module `vocabulary` whose first name is `name`, or `nothing`.
Base.@constprop :aggressive function stored_quantity(vocabulary::Module, name::Symbol)
    isdefined(vocabulary, name) || return nothing
    q = getglobal(vocabulary, name)
    q isa Quantity && nameof(q) === name && parentmodule(q) === vocabulary || return nothing
    return q
end

# What an approximation gives in place of the formula of a quantity, or `nothing`.
@inline function replacement(approximation::Approximation, q::Quantity)
    return replacement(q, replacements(approximation)...)
end
@inline replacement(::Quantity) = nothing
@inline function replacement(q::Quantity, pair::Pair, rest::Pair...)
    return pair.first === q ? pair.second : replacement(q, rest...)
end

# A replacement is a number or another quantity, which is evaluated by the same rule.  A
# variable is not replaced by a PN expression, which would make it depend on an order.
@inline substituted(number, q, binary, approximation, reducer) = number
@inline function substituted(
    other::Quantity, q, binary, approximation, reducer::R
) where {R}
    return value(other, binary, approximation, reducer)
end
function substituted(other::PNExpression, q::Variable, binary, approximation, reducer)
    return throw(
        ArgumentError(
            "\nThe approximation replaces the variable `$q` by the PN\n" *
            "expression `$other`, whose value depends on where a series is\n" *
            "truncated.  A variable can be replaced only by a number or\n" *
            "by another variable.\n" *
            "See the docstring of `PNApproximation`.",
        ),
    )
end

"""
    formula(q, binary, approximation)
    formula(q, binary, approximation, reducer)

The formula of the quantity `q`, which [`@variable`](@ref) and [`@pn_expression`](@ref)
write as a method of this function: the first form for a variable, and the second for a PN
expression.  A [`Derivative`](@ref) has a method of its own.  A formula is evaluated only
through this function, and a quantity is never called through it, because the value of a
quantity is its formula only where the binary does not store it and the approximation does
not replace it.
"""
function formula end

# A quantity without a formula for this kind of binary.  Without an approximation the
# error is the lack of one, which could have supplied the quantity.
function formula(q::Quantity, binary::Binary, approximation, reducer...)
    approximation isa NoApproximation &&
        throw(MissingApproximation(Symbol(approximation.quantity)))
    return throw(MissingVariable(Symbol(q), typeof(binary)))
end

# The formula of a variable cannot contain an expansion, so it does not take a reducer.
@inline formulated(q::Variable, binary, approximation, reducer) =
    formula(q, binary, approximation)
@inline function formulated(q::PNExpression, binary, approximation, reducer::R) where {R}
    return formula(q, binary, approximation, reducer)
end

# The PN order at which the series of `q` are truncated on this binary.
@inline function truncation(q::PNExpression, binary::Binary, approximation::Approximation)
    return truncation(incomplete(approximation), order(approximation, q), q, binary)
end
@inline truncation(::KeepIncomplete, O, q, binary) = O
@inline function truncation(::TruncateIncomplete, O, q, binary)
    complete = complete_order(q, spin_trait(binary), orbit_trait(binary))
    return min(O, Rational{Int}(complete))
end

# A PN expression that replaces another stands where the formula of that one would, so its
# series are truncated at the order of the one that it replaces.
@inline function substituted(
    other::PNExpression, q::PNExpression, binary, approximation, reducer::R
) where {R}
    O = Val(truncation(q, binary, approximation))
    return value(other, binary, atorder(approximation, O), reducer)
end

"""
    complete_order(q, spin_trait, orbit_trait)

The PN order through which the package's expression `q` is completely known, for binaries of
the given traits, counted from the leading term as [`order`](@ref) is.

It is declared beside the assembly of each of the package's expressions, as in
`complete_order(::typeof(ℱ), ::Type{<:AlignedSpins}, ::Type{<:NoneccentricOrbit}) = 3 / 2`,
and a declaration for a trait holds for every narrower trait that has none of its own.
Under [`TruncateIncomplete`](@ref), an expression stops at this order.  An expression with
no declaration has no such limit, which is the order `1//0`.
"""
function complete_order end
complete_order(::PNExpression, ::Type, ::Type) = typemax(Rational{Int})

"""
    c⁻¹exponent(q)

The power of `1/c` that the quantity `q` stands for, or `nothing` where it declares none.

A [`PNExpansionVariable`](@ref) declares its power in its type.  A PN expression that papers
use as an expansion parameter declares it with a method of this function, as in
`c⁻¹exponent(::typeof(γₚₙ)) = 2`, because `γₚₙ` stands for `G M / (r c^2)`.  A quantity that
declares a power is counted with it inside [`@pn_expansion`](@ref).
"""
function c⁻¹exponent end
c⁻¹exponent(::Quantity) = nothing
c⁻¹exponent(::PNExpansionVariable{N}) where {N} = N

"""
    dimension(q)

The [`Dimension`](@ref) of the quantity `q`, such as `𝐌` for the mass [`M₁`](@ref) and
`𝐀` for the phase [`Φ`](@ref).

A formula is evaluated in units with `G = c = 1`, in which the value of `q` is in the unit
of mass to the power [`mass_dimension`](@ref)`(dimension(q))`.  The dimension is declared
beside the definition of the quantity, as in `dimension(::typeof(M₁)) = 𝐌`, and that of a
family is declared once for all its members, as in `dimension(::eltype(h)) = 𝐋`.  The
dimension of a [`Derivative`](@ref) is that of its quantity divided by that of its variable,
and it isn't declared.  Every quantity of the vocabulary and every one of the package's
expressions declares a dimension, but a quantity of a paper's module need not.  A quantity
that a new state stores needs a declaration of its own, because the absolute tolerance of
an evolution is made from it.

The formulas are written with 1 rad = 1, as the papers write them, so an angle in a declared
dimension may be absent from the formula beside it.  For example, [`Ω`](@ref) is declared
as `𝐀 / 𝐓`, but its formula `c³ v³ / (G M)` has the dimension `𝐓^-1`.
"""
function dimension end

"""
    Expanding(q, binary, approximation)

The object that takes the place of the approximation inside an [`@pn_expansion`](@ref) of
the formula of `q`.  Its type is `Expanding{O}`, where `O` is the PN order at which the
series of `q` are truncated.

A quantity that is called with it gives its counted value.  One that declares a power of
`1/c` gives its value as a [`PNTerm`](@ref) of that power.  Without a declared power, a PN
expression gives its series, and a variable gives its value, as a plain number.  Each is
evaluated under the approximation set to the one order `O`, by [`atorder`](@ref), so a
series that is formed inside another is truncated at the order of the outer one.
"""
struct Expanding{O,A<:Approximation}
    approximation::A
end
@inline function Expanding(q::PNExpression, binary::Binary, approximation::Approximation)
    return Expanding(approximation, Val(truncation(q, binary, approximation)))
end
@inline function Expanding(approximation::Approximation, ::Val{O}) where {O}
    inside = atorder(approximation, Val(O))
    return Expanding{O,typeof(inside)}(inside)
end

@inline function (q::Quantity)(binary::Binary, context::Expanding)
    return counted(q, binary, context, Val(c⁻¹exponent(q)))
end
@inline function counted(q, binary, context::Expanding{O}, ::Val{k}) where {O,k}
    return PNTerm{O,k}(q(binary, context.approximation))
end
@inline function counted(q::Variable, binary, context::Expanding, ::Val{nothing})
    return q(binary, context.approximation)
end
@inline function counted(
    q::PNExpression, binary, context::Expanding{O}, ::Val{nothing}
) where {O}
    return series(value(q, binary, context.approximation, LinearSeries), Val(O))
end

# The end of an `@pn_expansion`: the series is truncated, and then summed or kept.
@inline function reduced(reducer::R, series::Series, ::Expanding{O}) where {R,O}
    return reducer(PNExpansion(series, Val(O)))
end
function reduced(reducer, number, ::Expanding)
    return throw(
        ArgumentError(
            "\nNothing inside this `@pn_expansion` is counted, so nothing\n" *
            "in it could ever be truncated.  The orders are counted by\n" *
            "`c`, by every quantity that declares a power of `1/c`, such\n" *
            "as `v` and `x`, and by every PN expression that is named\n" *
            "there.\n" *
            "See the docstring of `@pn_expansion`.",
        ),
    )
end

"""
    LinearSeries(series)

The series of one [`@pn_expansion`](@ref), while the series of the expression that has it
is being formed.

It accepts the operations under which the sum of the series stays the value of the
expression: the sum and the difference of two of them, a number added or subtracted, the
negative, the conjugate, a product with a number or a vector, and division by a number.  A
number that is added becomes part of the term of the power 0.  Every other operation is an
error, because the expression then has a value but does not have a series.
"""
struct LinearSeries{S<:PNExpansion}
    series::S
end

numbertype(::Type{LinearSeries{S}}) where {S} = numbertype(S)

Base.:+(a::LinearSeries) = a
Base.:-(a::LinearSeries) = LinearSeries(-a.series)
Base.conj(a::LinearSeries) = LinearSeries(conj(a.series))
Base.:/(a::LinearSeries, b::Number) = LinearSeries(a.series / b)
for operation ∈ (:+, :-)
    @eval begin
        function Base.$operation(a::LinearSeries, b::LinearSeries)
            return LinearSeries($operation(a.series, b.series))
        end
        Base.$operation(a::LinearSeries, b::Coefficient) =
            LinearSeries($operation(a.series, b))
        Base.$operation(a::Coefficient, b::LinearSeries) =
            LinearSeries($operation(a, b.series))
    end
end
for product ∈ (:(Base.:*), :(LinearAlgebra.dot), :(LinearAlgebra.cross))
    @eval begin
        $product(a::LinearSeries, b::Coefficient) = LinearSeries($product(a.series, b))
        $product(a::Coefficient, b::LinearSeries) = LinearSeries($product(a, b.series))
    end
end

# The error for any other operation that a formula applies to the series of an expansion.
function nonlinear()
    return throw(
        ArgumentError(
            "\nThis expression has a value but does not have a series,\n" *
            "because its formula does more to an `@pn_expansion` than add\n" *
            "to it and multiply it by a number.  To give it a series,\n" *
            "write the whole formula inside one `@pn_expansion`.\n" *
            "See the docstring of `expansion`, and \"How a formula is\n" *
            "evaluated\" in the Design section of the documentation.",
        ),
    )
end
for product ∈ (:(Base.:*), :(LinearAlgebra.dot), :(LinearAlgebra.cross))
    @eval $product(::LinearSeries, ::LinearSeries) = nonlinear()
end
Base.:/(::Union{Coefficient,LinearSeries}, ::LinearSeries) = nonlinear()
Base.:^(::LinearSeries, ::Number) = nonlinear()
Base.literal_pow(::typeof(^), ::LinearSeries, ::Val) = nonlinear()
for f ∈ (:inv, :sqrt, :cbrt, :log, :exp)
    @eval Base.$f(::LinearSeries) = nonlinear()
end

# What a PN expression gave, with its expansions left as series, as one series of the
# order `O`.  A plain value, from a formula without an expansion, is the term of the
# power 0.
@inline series(result::LinearSeries, O::Val) = PNExpansion(result.series, O)
@inline series(result, ::Val{O}) where {O} = PNTerm{O,0}(result)

"""
    expansion(q, binary, approximation)

The series of the PN expression `q`, as a truncated series in `1/c` whose sum is the value
`q(binary, approximation)`.

A series exists only where the formula of `q` is linear in its expansions, as a factor times
one [`@pn_expansion`](@ref) is, or such a product plus a number.  For any other formula,
such as one over an expansion, this raises an error, because no series has that sum.  A PN
expression with a plain value, which the binary stores or which a formula without an
expansion gives, has the series whose one term is that value.
"""
function expansion(q::PNExpression, binary::Binary, approximation::Approximation)
    O = Val(truncation(q, binary, approximation))
    return PNExpansion(series(value(q, binary, approximation, LinearSeries), O), O)
end

"""
    terms(q, first, last)
    terms(q, orders)

Inside [`@pn_expansion`](@ref), the terms of the series of `q` from the PN order `first`
through the PN order `last`, inclusive, or those whose PN orders are in the tuple `orders`.
The orders are counted, starting from 0, from the leading term of the series, as
[`order`](@ref) is.

This is how the package takes part of a series from a paper that prints more of it, so that
no term is added twice.  For example, `terms(Paper.E, 5, 6)` for the binding energy `E` of a
module `Paper` takes the 5PN, 5.5PN, and 6PN terms.  A half-integer order is written as a
ratio, as in `terms(q, 3 / 2, 5 / 2)`, and orders that are not in a row as a tuple, as in
`terms(q, (3 / 2, 5 / 2))`.
"""
function terms end

"""
    Family{name,N,V}

A family of quantities with `N` whole numbers for indices, such as the modes `h[ℓ, m]`.

`h[2, 2]` is the member with those indices.  It is a quantity whose type has the indices as
parameters, so the formula of a member is found when the code is compiled.  `eltype(h)` is
the type of every member, and [`family`](@ref) leads from a member back to `h`.  A
declaration that holds for the whole family is made for the family itself, as in
`@order_name h = :waveform`.
"""
struct Family{name,N,V} end

# A member is the one instance of its type.  It is read from the type, and not made by a
# call, because Revise deletes the constructor along with an edited definition.
Base.@constprop :aggressive function Base.getindex(
    ::Family{name,N,V}, indices::Vararg{Integer,N}
) where {name,N,V}
    return V{map(Int, indices)...}.instance
end
function Base.getindex(::Family{name,N}, indices::Integer...) where {name,N}
    return throw(
        ArgumentError(
            "\nA member of `$name` has $N indices.\n" *
            "Got `$name[$(join(indices, ", "))]`.\n" *
            "See the docstring of `Family`.",
        ),
    )
end
Base.eltype(::Type{Family{name,N,V}}) where {name,N,V} = V
Base.ndims(::Family{name,N}) where {name,N} = N
Base.nameof(::Family{name}) where {name} = name
Base.show(io::IO, family::Family) = print(io, nameof(family))

"""
    family(q)

The [`Family`](@ref) of which the quantity `q` is a member, as `h` is that of `h[2, 2]`, or
`nothing` for a quantity that is not a member of a family.
"""
family(::Quantity) = nothing

# A member of a family has the order name of its family, unless it declares one of its own.
order_name(q::Quantity) = isnothing(family(q)) ? :default : order_name(family(q))
order_name(::Family) = :default

# A quantity is shown as its name, and a member of a family with its indices.  It is
# printed in the same way, as in a message, where Julia would print a function otherwise.
function Base.show(io::IO, q::Quantity)
    print(io, nameof(q))
    indices = typeof(q).parameters
    isempty(indices) || print(io, "[", join(indices, ", "), "]")
    return nothing
end
Base.show(io::IO, ::MIME"text/plain", q::Quantity) = show(io, q)
Base.print(io::IO, q::Quantity) = show(io, q)
