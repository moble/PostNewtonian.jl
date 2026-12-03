# `@variable`, `@pn_expression`, `@pn_expansion`, and `@decimals`, which turn a formula
# typed as its paper prints it into methods of a quantity.

"""
    @variable name = formula
    @variable name
    @variable name::PNExpansionVariable{N} = formula
    @variable name(binary::Binary{<:SomeState}) = formula
    @variable name, ascii_name = formula
    @variable eq="4_6" name = formula

Define a [`Variable`](@ref): a quantity whose value does not depend on where any series is
truncated.

  - The first form gives the variable its formula, which may name only other variables.
  - The second defines a variable with no formula.  A state or the parameters have to store
    it, or an approximation has to supply it, as for a coefficient that a paper leaves open.
  - The third defines a [`PNExpansionVariable`](@ref), which stands for a quantity with the
    power `N` of `1/c` in it.
  - The fourth gives a formula for one kind of binary.
  - The fifth is any of these with a second name for the same quantity, which has to be pure
    ASCII.  A docstring in front of the definition is attached to both names, and the pair
    is recorded as a method of [`ascii_name`](@ref).
  - The last is any of these with the label of the equation that the formula transcribes.
    The name `Eq_4_6` is bound to the same quantity in the module, and nothing is recorded
    in [`ascii_name`](@ref).  The label has to be a string, because Julia reads `4_6` as the
    integer 46, and it is an error unless `Eq_` followed by the label is a valid name.

Inside the formula, the name of a quantity stands for its value on the binary, a name with
a module in front for the value of that module's quantity, and `binary` and `approximation`
for the two arguments themselves.  A half-integer power, as in `x^(3 / 2)`, is an integer
power of the square root that the quantity declares, so no root is computed.
"""
macro variable end

"""
    @pn_expression name = formula
    @pn_expression name
    @pn_expression name[ℓ, m] = formula
    @pn_expression name(binary::Binary{<:SomeState}) = formula
    @pn_expression name, ascii_name = formula
    @pn_expression eq="4_6" name = formula

Define a [`PNExpression`](@ref): a quantity whose value depends on where a series is
truncated.

The forms are the same as those used for [`@variable`](@ref), and a formula is read in the
same way.  A PN expression can be given its formula later.  A symbol that a paper leaves
open is a variable instead, because its value does not depend on any order.  A PN expression
with indices is a member of a family, such as the modes `h[ℓ, m]`: given explicit indices
like `h[2, 1]`, it is the formula for that particular member; written with general indices
like `h[ℓ, m]`, it is the formula for every member that has no explicit formula.

A formula usually contains an [`@pn_expansion`](@ref), which marks its series.  A formula
with no expansion of its own is still that of a PN expression if it names one, because its
value depends on where the series of that one is truncated.
"""
macro pn_expression end

"""
    @pn_expansion(series)

Inside a formula, the series in `1/c`, truncated at the [`order`](@ref) that the
approximation gives.

Three kinds of thing may be named in the series.  A quantity that declares the power `N` of
`1/c`, as a [`PNExpansionVariable`](@ref) does, is counted as its value over `c^N`.  A PN
expression that does not declare a power stands for its series, so that series are combined
term by term and truncated once.  Everything else is an ordinary number.

The series is truncated relative to the factor in front of it, which stays outside, as
papers print it.  A ratio or a reciprocal of series has infinitely many terms, so an order
that keeps every known term cannot truncate it; at that order, it is carried to the highest
power that is present in its operands.  When the value of the formula is used, the expansion
is the sum of the truncated series, and when called with [`expansion`](@ref), it is the
series itself.
"""
macro pn_expansion end

"""
    @decimals definition
    @decimals @pn_expansion(series)
    @decimals number

State that the use of decimal literals inside is intentional.

A decimal literal anywhere else in a reference module is an error, so that nobody writes
`12.0` for `12`.  This is for a formula given with decimals, such as the coefficients of a
fit.
"""
macro decimals end

# The parts of one definition.  It is `target` or `target = formula`, with the label of an
# equation in front as the keyword `eq`.  The target is `name`, `name::Kind`,
# `name[indices...]`, or `name(binary::SomeBinary)`, alone or followed by a second name.
struct Definition
    name::Symbol
    kind::Any                         # the kind written in the target, or `nothing`
    indices::Union{Vector{Any},Nothing}
    binary::Any                       # the kind of binary that the formula is for
    spelling::Union{Symbol,Nothing}
    label::Union{Symbol,Nothing}
    formula::Union{Some{Any},Nothing}
end

function Definition(arguments)
    1 ≤ length(arguments) ≤ 2 || throw(
        ArgumentError(
            "a definition is `name = formula`, with at most the keyword `eq` in front " *
            "of it; got $(length(arguments)) arguments",
        ),
    )
    label = length(arguments) == 2 ? label_name(arguments[1]) : nothing
    statement = arguments[end]
    target, formula = if Meta.isexpr(statement, :(=), 2)
        statement.args[1], Some{Any}(statement.args[2])
    else
        statement, nothing
    end
    spelling = nothing
    if Meta.isexpr(target, :tuple, 2)
        target, spelling = target.args
        (spelling isa Symbol && isascii(String(spelling))) || throw(
            ArgumentError(
                "the second name of a definition is the ASCII spelling of the first; " *
                "got `$spelling`",
            ),
        )
    end
    if target isa Symbol
        return Definition(target, nothing, nothing, Binary, spelling, label, formula)
    elseif Meta.isexpr(target, :(::), 2) && target.args[1] isa Symbol
        name, kind = target.args
        return Definition(name, kind, nothing, Binary, spelling, label, formula)
    elseif Meta.isexpr(target, :ref) && target.args[1] isa Symbol && length(target.args) > 1
        name, indices = target.args[1], target.args[2:end]
        all(index -> index isa Union{Symbol,Integer}, indices) || throw(
            ArgumentError(
                "an index of `$name` in a definition is a name or a whole number; got " *
                "`$target`",
            ),
        )
        return Definition(name, nothing, indices, Binary, spelling, label, formula)
    elseif Meta.isexpr(target, :call, 2) &&
        target.args[1] isa Symbol &&
        Meta.isexpr(target.args[2], :(::), 2) &&
        target.args[2].args[1] === :binary
        name, binary = target.args[1], target.args[2].args[2]
        return Definition(name, nothing, nothing, binary, spelling, label, formula)
    end
    return throw(
        ArgumentError(
            "the target of a definition is `name`, `name::Kind`, `name[indices...]`, " *
            "or `name(binary::SomeBinary)`; got `$target`",
        ),
    )
end

# The name that a label binds, as in `Eq_4_6` for `eq="4_6"`.
function label_name(keyword)
    (Meta.isexpr(keyword, :(=), 2) && keyword.args[1] === :eq) || throw(
        ArgumentError(
            "the one keyword of a definition is `eq`, as in `eq=\"4_6\"`; got `$keyword`",
        ),
    )
    label = keyword.args[2]
    (label isa String && !isempty(label) && Base.isidentifier("Eq_" * label)) || throw(
        ArgumentError(
            "a label is a string that makes a valid name after `Eq_`, as in " *
            "`eq=\"4_6\"`, because Julia reads `4_6` as 46 and `4.6` as a decimal; got " *
            "`$(repr(label))`",
        ),
    )
    return Symbol("Eq_", label)
end
