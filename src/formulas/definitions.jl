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
truncated.  A definition can be written only inside a formula module, which
[`@formulas`](@ref) makes.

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
for the two arguments themselves.  A half-integer power, as in `x^(3 / 2)`, is evaluated
as an integer power of the square root: here, the cube of `√x`.
"""
macro variable(arguments...)
    return esc(definition(__module__, __source__, Variable, arguments))
end

"""
    @pn_expression name = formula
    @pn_expression name
    @pn_expression name[ℓ, m] = formula
    @pn_expression name(binary::Binary{<:SomeState}) = formula
    @pn_expression name, ascii_name = formula
    @pn_expression eq="4_6" name = formula
    @pn_expression name = Derivative(q, variable)

Define a [`PNExpression`](@ref): a quantity whose value depends on where a series is
truncated.

The forms are the same as those used for [`@variable`](@ref), and a formula is read in the
same way.  Like a variable, a PN expression can be defined only inside a formula module.  A
PN expression can be given its formula later.  A symbol that a paper leaves open is a
variable instead, because its value does not depend on any order.  A PN expression with
indices is a member of a family, such as the modes `h[ℓ, m]`: given explicit indices like
`h[2, 1]`, it is the formula for that particular member; written with general indices like
`h[ℓ, m]`, it is the formula for every member that has no explicit formula.

A formula usually contains an [`@pn_expansion`](@ref), which marks its series.  A formula
with no expansion of its own is still that of a PN expression if it names one, because its
value depends on where the series of that one is truncated.

The last form names a quantity that is made from others when the module is loaded, such as
a [`Derivative`](@ref).  Its formula is a call of the type of that quantity, and the name is
bound to what the call returns, so `ℰ′` in
`@pn_expression ℰ′, binding_energy_deriv = Derivative(ℰ, v)` is `Derivative(ℰ, v)` itself.
It does not have a formula of its own, so its target is a name, with at most its ASCII
spelling and a label.
"""
macro pn_expression(arguments...)
    return esc(definition(__module__, __source__, PNExpression, arguments))
end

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
macro pn_expansion(arguments...)
    return throw(
        ArgumentError(
            "\n`@pn_expansion` was used outside the formula of a\n" *
            "definition.  It marks a series inside the formula of\n" *
            "`@pn_expression`, and has no meaning anywhere else.\n" *
            "See the docstring of `@pn_expansion`.",
        ),
    )
end

"""
    @decimals definition
    @decimals @pn_expansion(series)
    @decimals number

State that the use of decimal literals inside is intentional.

A decimal literal anywhere else in a formula module is an error, so that nobody writes
`12.0` for `12`.  This is for a formula given with decimals, such as the coefficients of a
fit.
"""
macro decimals(expression)
    return esc(exact(expression, __source__, true))
end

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
            "\nA definition should be `name = formula`, with at most the\n" *
            "keyword `eq` in front of it.  The name may be a pair of a\n" *
            "name and its ASCII spelling, as in `M, total_mass`.\n" *
            "Got $(length(arguments)) arguments.\n" *
            "See the docstring of `@variable`.",
        ),
    )
    statement = arguments[end]
    # Version 0.10 of the package took a function here, alone or after the position of its
    # `PNSystem` among the arguments.
    Meta.isexpr(statement, :function) && throw(
        ArgumentError(
            "\nThis is how a quantity was defined in version 0.10 of this\n" *
            "package: as a function of a `PNSystem`.  Since version 1, a\n" *
            "definition is `name = formula`, written inside a module made\n" *
            "by `@formulas`.\n" *
            "Got `function $(statement.args[1])`.\n" *
            "See the docstrings of `@formulas` and `@pn_expression`.",
        ),
    )
    label = length(arguments) == 2 ? label_name(arguments[1]) : nothing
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
                "\nThe second name of a definition should be the ASCII spelling\n" *
                "of the first.\n" *
                "Got `$spelling`.\n" *
                "See the docstring of `@variable`.",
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
                "\nAn index of `$name` in a definition should be a name or a\n" *
                "whole number.\n" *
                "Got `$target`.\n" *
                "See the docstring of `@pn_expression`.",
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
            "\nThe target of a definition should be `name`, `name::Kind`,\n" *
            "`name[indices...]`, or `name(binary::SomeBinary)`.\n" *
            "Got `$target`.\n" *
            "See the docstring of `@variable`.",
        ),
    )
end

# The name that a label binds, as in `Eq_4_6` for `eq="4_6"`.
function label_name(keyword)
    (Meta.isexpr(keyword, :(=), 2) && keyword.args[1] === :eq) || throw(
        ArgumentError(
            "\nThe only keyword of a definition is `eq`, as in `eq=\"4_6\"`.\n" *
            "Got `$keyword`.\n" *
            "See the docstring of `@variable`.",
        ),
    )
    label = keyword.args[2]
    (label isa String && !isempty(label) && Base.isidentifier("Eq_" * label)) || throw(
        ArgumentError(
            "\nA label should be a string that makes a valid variable name\n" *
            "(identifier) after `Eq_`, as in `eq=\"4_6\"`.  Note that Julia\n" *
            "reads a literal `4_6` (outside of a string) as 46 and `4.6`\n" *
            "as a decimal.\n" *
            "Got `$(repr(label))`.\n" *
            "See the docstring of `@variable`.",
        ),
    )
    return Symbol("Eq_", label)
end

# The statements that a definition expands to, as one block.  The first definition of a
# quantity declares it.  A later one gives it a formula, and so does one in another module,
# which has the quantity from elsewhere.
function definition(mod::Module, source::LineNumberNode, kind::Type, arguments)
    d = Definition(arguments)
    isformulamodule(mod) || throw(
        ArgumentError(
            "\nA quantity can be defined only inside a formula module,\n" *
            "which is a module made by `@formulas`.  The numbers of a\n" *
            "formula stay exact there, and every formula checks the\n" *
            "domain of its module first.\n" *
            "Got `@$(macro_name(kind)) $(d.name)` in the module `$mod`.\n" *
            "See the docstring of `@formulas`, and \"How a formula is\n" *
            "evaluated\" in the Design section of the documentation.",
        ),
    )
    (kind === Variable || d.kind === nothing) || throw(
        ArgumentError(
            "\nOnly a variable states its kind, as in\n" *
            "`@variable x::PNExpansionVariable{2}`.\n" *
            "Got `$(d.name)::$(d.kind)` in `@pn_expression`.\n" *
            "See the docstring of `@pn_expression`.",
        ),
    )
    made = quantity_type(mod, d.formula)
    if made !== nothing
        target = first(arguments[end].args)
        return Expr(:block, binding(d, kind, made, target), naming(source, d)...)
    end
    existing = defined(mod, d, kind)
    statements = Any[]
    if existing === nothing
        append!(statements, declaration(source, d, kind))
    elseif Base.binding_module(mod, d.name) !== mod
        owner = Base.binding_module(mod, d.name)
        (d.kind === nothing && d.spelling === nothing && d.formula !== nothing) || throw(
            ArgumentError(
                "\n`$(d.name)` is a quantity of another module, so a definition here\n" *
                "can give it a formula, but it cannot declare it, give it a\n" *
                "kind, or give it a second name.\n" *
                "Quantity: `$owner.$(d.name)`\n" *
                "Module: `$mod`\n" *
                "See the docstring of `@variable`.",
            ),
        )
    elseif d.kind !== nothing
        push!(statements, same_kind(d))
    end
    append!(statements, naming(source, d))
    d.formula === nothing || push!(statements, method(mod, source, d, kind))
    return Expr(:block, statements...)
end

# The type of quantity that a formula calls, as `Derivative` in `Derivative(ℰ, v)`, or
# `nothing`.  Such a formula makes a quantity when the module is loaded, and the definition
# names that quantity.
quantity_type(::Module, ::Nothing) = nothing
function quantity_type(mod::Module, formula::Some)
    call = something(formula)
    Meta.isexpr(call, :call) || return nothing
    callee = resolved(mod, first(call.args))
    return callee isa Type && callee <: Quantity ? callee : nothing
end

# What a name, or a name with modules in front, refers to in a module, or `nothing`.
resolved(mod::Module, name::Symbol) = isdefined(mod, name) ? getglobal(mod, name) : nothing
function resolved(mod::Module, path::Expr)
    (Meta.isexpr(path, :., 2) && path.args[2] isa QuoteNode) || return nothing
    outer = resolved(mod, path.args[1])
    return outer isa Module ? resolved(outer, path.args[2].value) : nothing
end
resolved(::Module, _) = nothing

# The constant that names the quantity made by the formula of a definition, as in
# `const ℰ′ = Derivative(ℰ, v)`.  That quantity does not have a formula of its own.
function binding(d::Definition, kind::Type, made::Type, target)
    (d.indices === nothing && d.binary === Binary && d.kind === nothing) || throw(
        ArgumentError(
            "\nA definition whose formula makes a quantity, as\n" *
            "`ℰ′ = Derivative(ℰ, v)` does, names that quantity, so its\n" *
            "target is a name, with at most its ASCII spelling.\n" *
            "Got `$target`.\n" *
            "See the docstring of `@pn_expression`.",
        ),
    )
    made <: kind || throw(
        ArgumentError(
            "\nThe formula of this definition makes a quantity that is\n" *
            "not a `$(nameof(kind))`, so `@$(macro_name(kind))` cannot name it.\n" *
            "Got `$(d.name) = $(something(d.formula))`.\n" *
            "See the docstrings of `@variable` and `@pn_expression`.",
        ),
    )
    return :(const $(d.name) = $(something(d.formula)))
end

# The statements that attach a docstring to the name of a definition and bind its second
# name and its label.
function naming(source::LineNumberNode, d::Definition)
    statements = Any[documented(source, d.name)]
    d.spelling === nothing || append!(statements, second_name(source, d))
    d.label === nothing || push!(statements, :(const $(d.label) = $(labeled(d))))
    return statements
end

# Whether the arithmetic of a module is the package's own, which is what makes it a
# formula module: its numbers are exact, and its formulas check its domain first.
isformulamodule(mod::Module) = isdefined(mod, :/) && getglobal(mod, :/) === PNBase.:/

# The quantity or the family that the module has under the name of a definition, or
# `nothing`, with an error for whatever the definition cannot be about.
function defined(mod::Module, d::Definition, kind::Type)
    hasname(mod, d.name) || return nothing
    existing = getglobal(mod, d.name)
    isfamily = d.indices !== nothing
    type = existing isa Family ? eltype(typeof(existing)) : typeof(existing)
    what = isfamily ? "a family of quantities" : "a quantity"
    existing isa (isfamily ? Family : Quantity) || throw(
        ArgumentError(
            "\nA definition cannot give `$(d.name)` a formula, because `$(d.name)` is\n" *
            "already defined in this module as something that is not\n" *
            "$what.\n" *
            "Got `$(repr(existing))`.\n" *
            "See the docstring of `@variable`.",
        ),
    )
    nameof(existing) === d.name || throw(
        ArgumentError(
            "\n`$(d.name)` is another name of `$(nameof(existing))`, and a formula is\n" *
            "given under the first name.\n" *
            "See the docstring of `@variable`.",
        ),
    )
    type <: kind || throw(
        ArgumentError(
            "\n`$(d.name)` is not a `$(nameof(kind))`, so `@$(macro_name(kind))`\n" *
            "cannot give it a formula.\n" *
            "See the docstrings of `@variable` and `@pn_expression`.",
        ),
    )
    isfamily &&
        ndims(existing) != length(d.indices) &&
        throw(
            ArgumentError(
                "\nA member of `$(d.name)` has $(ndims(existing)) indices.\n" *
                "Got `$(d.name)[$(join(d.indices, ", "))]`.\n" *
                "See the docstring of `@pn_expression`.",
            ),
        )
    return existing
end

# Whether the name is the module's own or one that it has by `import`, which are the names
# that Julia lets a module add to.  A name that is there only because a module that it is
# `using` exports it is defined anew, as an assignment would define it.
function hasname(mod::Module, name::Symbol)
    isdefined(mod, name) || return false
    Base.binding_module(mod, name) === mod && return true
    return name ∈ names(mod; all=true, imported=true)
end

macro_name(::Type{Variable}) = :variable
macro_name(::Type{PNExpression}) = :pn_expression

# The declaration of a quantity: a type of which the quantity is the one instance, or for a
# family, a type with a parameter for each index and the method of `family` that leads from
# each member to the family.  The type is named `#name`, as Julia names the type of a
# function, so that `nameof` gives the name of the quantity.
function declaration(source::LineNumberNode, d::Definition, kind::Type)
    name, T = d.name, Symbol("#", d.name)
    supertype = something(d.kind, kind)
    if d.indices === nothing
        type, quantity = T, :($T())
    else
        parameters = [Symbol(:index, i) for i ∈ eachindex(d.indices)]
        family = :($Family{$(QuoteNode(name)),$(length(parameters)),$T}())
        type, quantity = :($T{$(parameters...)}), family
    end
    declarations = Any[
        Expr(:struct, false, :($type <: $supertype), Expr(:block, source)),
        :(const $name = $quantity),
    ]
    d.indices === nothing || push!(declarations, :($(@__MODULE__).family(::$T) = $name))
    return declarations
end

# A kind that is stated again, for a quantity that exists, has to be the kind that it has.
function same_kind(d::Definition)
    message =
        "\nThe kind of a quantity is stated where the quantity is first\n" *
        "defined, and `$(d.name)` was not defined with this kind.\n" *
        "Got `$(d.name)::$(d.kind)`.\n" *
        "See the docstring of `@variable`."
    return :(
        $supertype($typeof($(d.name))) === $(d.kind) || $throw($ArgumentError($message))
    )
end

# Where a docstring in front of a definition is attached, which is the name.
function documented(source::LineNumberNode, name::Symbol)
    return Expr(:macrocall, GlobalRef(Core, Symbol("@__doc__")), source, name)
end

# The second name of a quantity, with the two methods that record the pair.
function second_name(source::LineNumberNode, d::Definition)
    name, spelling, here = QuoteNode(d.name), QuoteNode(d.spelling), @__MODULE__
    recorded(f, from, to) =
        Expr(:function, :($here.$f(::$Val{$from})), Expr(:block, source, to))
    return Any[
        :(const $(d.spelling) = $(d.name)),
        documented(source, d.spelling),
        recorded(:ascii_name, name, spelling),
        recorded(:unicode_name, spelling, name),
    ]
end

# What the label of a definition is bound to: the quantity, or the member of a family.
function labeled(d::Definition)
    d.indices === nothing && return d.name
    all(index -> index isa Integer, d.indices) || throw(
        ArgumentError(
            "\nA label belongs to one quantity, and\n" *
            "`$(d.name)[$(join(d.indices, ", "))]` is the formula of every member\n" *
            "that does not have its own.\n" *
            "See the docstring of `@pn_expression`.",
        ),
    )
    return :($(d.name)[$(d.indices...)])
end

# The method of `formula` that holds the formula of a definition.  It is written for the
# type of the quantity, as in `::typeof(E)`, or for the type of a member of a family.
function method(mod::Module, source::LineNumberNode, d::Definition, kind::Type)
    name, here = d.name, @__MODULE__
    indices = something(d.indices, Any[])
    type = d.indices === nothing ? :($typeof($name)) : :($eltype($name){$(indices...)})
    parameters = Any[index for index ∈ indices if index isa Symbol]
    q = gensym(name)
    arguments = Any[:($q::$type), :(binary::$(d.binary)), :approximation]
    reducer = nothing
    if kind === PNExpression
        reducer, R = gensym(:reducer), gensym(:R)
        push!(arguments, :($reducer::$R))
        push!(parameters, R)
    end
    formula = exact(something(d.formula), source, false)
    locals = Set{Symbol}((:binary, :approximation))
    union!(locals, Iterators.filter(index -> index isa Symbol, indices))
    assigned!(locals, formula)
    plain = d.indices === nothing ? name : nothing
    reading = Reading(
        mod, kind, plain, q, locals, :approximation, reducer, false, Set{Symbol}()
    )
    body = translated(formula, reading)
    refused = :($IncompatibleBinary(
        $(QuoteNode(name)), $mod, $typeof(binary), $typeof(approximation)
    ))
    check = Expr(
        :||, :($(GlobalRef(mod, :iscompatible))(binary, approximation)), :($throw($refused))
    )
    call = Expr(:call, :($here.formula), arguments...)
    signature = isempty(parameters) ? call : Expr(:where, call, parameters...)
    return Expr(
        :function,
        signature,
        Expr(:block, source, check, Expr(:let, bindings(reading), Expr(:block, body))),
    )
end

# The names that a formula assigns, or binds as the arguments of a function or as the
# variables of a loop.  They are local to the formula, and hide a quantity of the same name.
assigned!(names, x) = names
function assigned!(names, ex::Expr)
    ex.head ∈ (:quote, :inert) && return names
    if ex.head ∈ (:(=), :->, :function) && !isempty(ex.args)
        bound!(names, ex.args[1])
    end
    # A field of a named tuple, as in `(a=1, b=2)`, is not an assignment.
    field(x) = (ex.head === :tuple && Meta.isexpr(x, :(=), 2)) ? x.args[2] : x
    foreach(arg -> assigned!(names, field(arg)), ex.args)
    return names
end
bound!(names, x) = names
bound!(names, name::Symbol) = push!(names, name)
function bound!(names, ex::Expr)
    if ex.head ∈ (:(::), :kw, :<:)
        # `x::T`, `x = 4`, and `T <: Real` bind the name in front, and `::T` binds none.
        length(ex.args) == 2 && bound!(names, ex.args[1])
    elseif ex.head ∈ (:tuple, :call, :parameters, :where, :...)
        foreach(arg -> bound!(names, arg), ex.args)
    end
    return names
end

# What is known while a formula is read.  A formula is read once outside every
# `@pn_expansion`, and the inside of each expansion is a reading of its own.
struct Reading
    mod::Module
    kind::Type                      # of the quantity that is being defined
    name::Union{Symbol,Nothing}     # its name, unless it is a member of a family
    self::Symbol                    # the argument of the formula that is the quantity
    locals::Set{Symbol}             # the names that hide quantities
    approximation::Symbol           # the name of the approximation, or of a context
    reducer::Union{Symbol,Nothing}  # the name of the reducer, outside an expansion
    inside::Bool                    # whether this is the inside of an expansion
    named::Set{Symbol}              # the quantities that the formula has named so far
end

# The quantity that a bare name stands for in a formula, or `nothing`.  This is settled
# when the macro is expanded, which is why a formula stands below what it names.
function quantity(reading::Reading, name::Symbol)
    (name ∉ reading.locals && isdefined(reading.mod, name)) || return nothing
    value = getglobal(reading.mod, name)
    value isa Quantity || return nothing
    (reading.kind === Variable && value isa PNExpression) && throw(
        ArgumentError(
            "\nThe formula of a variable should name only variables, so\n" *
            "that its value does not depend on any order, and `$name` is a\n" *
            "PN expression.\n" *
            "See the docstrings of `@variable` and `@pn_expression`.",
        ),
    )
    return value
end

# Each quantity that a reading named, bound to its value, or inside an expansion to its
# counted value.
function bindings(reading::Reading)
    names = sort!(collect(reading.named))
    values = [getglobal(reading.mod, name) for name ∈ names]
    approximation = reading.approximation
    return Expr(
        :block,
        (:($name = $q(binary, $approximation)) for (name, q) ∈ zip(names, values))...,
    )
end

# The formula as it is evaluated.  Section 3.2 of the plan lists what changes: a name of a
# quantity becomes its value, a power that is a ratio becomes a whole power of a root, and
# an expansion is evaluated with its orders counted.  The arithmetic is not touched.
translated(x, ::Reading) = x
function translated(name::Symbol, reading::Reading)
    isself(reading, name) && throw(circular(name))
    quantity(reading, name) === nothing || push!(reading.named, name)
    return name
end
function translated(ex::Expr, reading::Reading)
    again(x) = translated(x, reading)
    if ismacro(ex, Symbol("@pn_expansion"))
        return translated_expansion(ex, reading)
    elseif ex.head ∈ (:quote, :inert)
        return ex
    elseif ex.head === :macrocall
        return Expr(:macrocall, ex.args[1:2]..., map(again, ex.args[3:end])...)
    elseif isqualified(ex) || ex.head === :ref
        name = as_named(ex, reading)
        return Expr(:call, named, reading.kind, name, :binary, reading.approximation)
    elseif ex.head === :call
        return translated_call(ex.args[1], ex.args[2:end], reading)
    elseif ex.head === :do && Meta.isexpr(ex.args[1], :call)
        # The block is the first argument of the call, which is therefore left as it is.
        call = written_call(ex.args[1].args[1], ex.args[1].args[2:end], reading)
        return Expr(:do, call, again(ex.args[2]))
    elseif ex.head ∈ (:(=), :kw) && length(ex.args) == 2
        return Expr(ex.head, ex.args[1], again(ex.args[2]))
    elseif ex.head === :. && length(ex.args) == 2 && ex.args[1] isa Symbol
        return Expr(:., ex.args[1], again(ex.args[2]))
    end
    return Expr(ex.head, map(again, ex.args)...)
end

# A name with something in front of a dot, as it is named, and not its value.  What is in
# front is read as the formula is, so `χ⃗₁.z` is a component of the value of `χ⃗₁`.
isqualified(ex) = Meta.isexpr(ex, :., 2) && ex.args[2] isa QuoteNode
function qualified(ex::Expr, reading::Reading)
    return Expr(:., translated(ex.args[1], reading), ex.args[2])
end

# A formula that names its own quantity would be evaluated without end.  The quantity may
# still be called, as in `E(swapped(binary))`, which is its value on another binary.
isself(reading::Reading, name) = name === reading.name && name ∉ reading.locals
function circular(name::Symbol)
    return ArgumentError(
        "\nThe formula of `$name` names `$name` itself, so its evaluation\n" *
        "would never end.  A formula can call its own quantity on\n" *
        "another binary, as in `$name(swapped(binary))`.\n" *
        "See the docstring of `@variable`.",
    )
end

# A member of a family as it is named, and not its value.
function member(ex::Expr, reading::Reading)
    again(x) = translated(x, reading)
    family = isqualified(ex.args[1]) ? qualified(ex.args[1], reading) : again(ex.args[1])
    return Expr(:ref, family, map(again, ex.args[2:end])...)
end

# What an expression names, and not its value: the quantity of a bare name, a name with
# something in front of a dot, or a member of a family.  Anything else is `nothing`.
function as_named(ex, reading::Reading)
    ex isa Symbol && return quantity(reading, ex)
    isqualified(ex) && return qualified(ex, reading)
    Meta.isexpr(ex, :ref) && return member(ex, reading)
    return nothing
end

# A call.  A power is rewritten, the orders of `terms` are put where the compiler reads
# them, and a name in call position may be a quantity, which is then called on its one
# argument under the approximation.
function translated_call(f, arguments, reading::Reading)
    again(x) = translated(x, reading)
    if f === :^ && length(arguments) == 2
        return translated_power(arguments..., reading)
    elseif f === :terms && length(arguments) > 1
        return Expr(:call, f, again(arguments[1]), map(chosen_orders, arguments[2:end])...)
    elseif isself(reading, f) && get(arguments, 1, nothing) === :binary
        throw(circular(f))
    elseif length(arguments) == 1 && !Meta.isexpr(arguments[1], (:parameters, :kw, :...))
        callee = called_name(f, reading)
        callee === nothing || return Expr(
            :call,
            called,
            reading.kind,
            callee,
            again(arguments[1]),
            reading.approximation,
        )
    end
    return written_call(f, arguments, reading)
end

# A call as it is written, which is how a quantity is called in any other way, as in
# `E(other, approximation)`.  What is called is taken as it is named, and not for its
# value, because the name of a quantity may be bound to its value here.
function written_call(f, arguments, reading::Reading)
    again(x) = translated(x, reading)
    head = as_named(f, reading)
    head === nothing && (head = again(f))
    return Expr(:call, head, map(again, arguments)...)
end

# What stands in call position, where it may be a quantity: a name that the module does
# not have yet, or has as a quantity; a name with a module in front; and a member of a
# family.  `nothing` means an ordinary function, whose call is left as it is.
function called_name(f, reading::Reading)
    if f isa Symbol
        (Base.isoperator(f) || f ∈ reading.locals) && return nothing
        isdefined(reading.mod, f) || return GlobalRef(reading.mod, f)
    end
    return as_named(f, reading)
end

# The orders that `terms` is given, as a `Val` where they are written out, so that the
# terms that are kept are known when the code is compiled.
function chosen_orders(ex)
    orders = Meta.isexpr(ex, :tuple) ? map(written_ratio, ex.args) : written_ratio(ex)
    (orders === nothing || any(isnothing, orders)) && return ex
    return Val(orders isa Rational ? orders : Tuple(orders))
end

# The ratio that an expression writes out in whole numbers, as in `3 / 2`, or `nothing`.
written_ratio(x) = nothing
written_ratio(x::Integer) = Rational{Int}(x)
function written_ratio(ex::Expr)
    if Meta.isexpr(ex, :call, 2) && ex.args[1] === :-
        ratio = written_ratio(ex.args[2])
        return ratio === nothing ? nothing : -ratio
    elseif Meta.isexpr(ex, :call, 3) && ex.args[1] ∈ (:/, ://)
        ratios = written_ratio(ex.args[2]), written_ratio(ex.args[3])
        return any(isnothing, ratios) ? nothing : ratios[1] // ratios[2]
    end
    return nothing
end

# `a^(n / 2)` is the whole power `n` of the square root of `a`, and `a^(n / 3)` that of its
# cube root, so that the exponent of a term stays a whole number.  Every other power is left
# to the arithmetic, which takes a root only where the exponent needs one.
function translated_power(base, exponent, reading::Reading)
    ratio = written_ratio(exponent)
    raised(x, n) = n == 1 ? x : Expr(:call, :^, x, Int(n))
    if ratio !== nothing && denominator(ratio) == 2
        return raised(Expr(:call, :√, translated(base, reading)), numerator(ratio))
    elseif ratio !== nothing && denominator(ratio) == 3
        return raised(Expr(:call, :∛, translated(base, reading)), numerator(ratio))
    end
    return Expr(:call, :^, translated(base, reading), translated(exponent, reading))
end

# Whether an expression is a call of the macro `name`, with or without a module in front.
function ismacro(ex, name::Symbol)
    Meta.isexpr(ex, :macrocall) || return false
    called = ex.args[1]
    called isa GlobalRef && (called = called.name)
    isqualified(called) && (called = called.args[2].value)
    return called === name
end

# An expansion: each quantity that is named inside is counted, and the series is truncated
# and then summed or kept, as the caller of the formula asked.
function translated_expansion(ex::Expr, reading::Reading)
    reading.kind === Variable && throw(
        ArgumentError(
            "\nThe formula of a variable cannot have an `@pn_expansion`,\n" *
            "because its value does not depend on where a series is\n" *
            "truncated.  Define a PN expression instead.\n" *
            "See the docstrings of `@variable` and `@pn_expression`.",
        ),
    )
    reading.inside && throw(
        ArgumentError(
            "\nAn `@pn_expansion` cannot be given inside another.  The\n" *
            "outer one already marks the whole series.\n" *
            "See the docstring of `@pn_expansion`.",
        ),
    )
    length(ex.args) == 3 || throw(
        ArgumentError(
            "\n`@pn_expansion` takes one series, as in\n" *
            "`@pn_expansion(1 + x)`.  Since version 1 of this package, a\n" *
            "`PNSystem` is not given in front of the series.\n" *
            "Got `$ex`.\n" *
            "See the docstring of `@pn_expansion`.",
        ),
    )
    context = gensym(:context)
    inside = Reading(
        reading.mod,
        reading.kind,
        reading.name,
        reading.self,
        reading.locals,
        context,
        nothing,
        true,
        Set{Symbol}(),
    )
    series = translated(ex.args[3], inside)
    counted = Expr(:block, :($reduced($(reading.reducer), $series, $context)))
    made = :($context = $Expanding($(reading.self), binary, approximation))
    return Expr(:let, made, Expr(:let, bindings(inside), counted))
end

# What a name with a module in front, or a member of a family, stands for in a formula: the
# value of a quantity, and anything else as it is.  These are found when the code runs, so
# they may be defined below the formula.  `kind` is that of the quantity being defined.
@inline named(kind, q::Quantity, binary, approximation) = q(binary, approximation)
@inline named(kind, x, binary, approximation) = x
function named(::Type{Variable}, q::PNExpression, binary, approximation)
    return throw(
        ArgumentError(
            "\nThe formula of a variable should name only variables, so\n" *
            "that its value does not depend on any order, and `$q` is a\n" *
            "PN expression.\n" *
            "See the docstrings of `@variable` and `@pn_expression`.",
        ),
    )
end

# Inference would give up on a member of a family that names another member through the
# same general formula, as `h[7, -1]` does; this tells the compiler that the recursion ends.
# So a general member must only name members that reach an explicit one, or inference
# would not end.
if hasfield(Method, :recursion_relation)
    for method ∈ methods(named)
        method.recursion_relation = Returns(true)
    end
end

# A name in call position with one argument, as in `ℱ(aligned(binary))`: a quantity is
# evaluated on the other binary under the same approximation, and anything else is called.
@inline called(kind, q::Quantity, other, approximation) = q(other, approximation)
@inline called(kind, f::F, argument, approximation) where {F} = f(argument)
function called(kind::Type{Variable}, q::PNExpression, other, approximation)
    return named(kind, q, other, approximation)
end

# A floating-point literal in a formula is an error, so that nobody writes `12.0` for `12`.
# Inside `@decimals`, and everywhere if `allowed`, it is the decimal that is written, as a
# ratio.  `line` is where the expression stands, for the message.
exact(x, line, allowed::Bool) = x
function exact(x::AbstractFloat, line, allowed::Bool)
    allowed || throw(refusal(x, line))
    return written_decimal(x)
end
function exact(ex::Expr, line, allowed::Bool)
    ex.head ∈ (:quote, :inert) && return ex
    if ismacro(ex, Symbol("@decimals")) && length(ex.args) == 3
        return exact(ex.args[3], ex.args[2], true)
    end
    arguments = map(ex.args) do argument
        argument isa LineNumberNode && (line = argument)
        return exact(argument, line, allowed)
    end
    return Expr(ex.head, arguments...)
end

# The ratio that a decimal literal spells, as in `53//10` for `5.3`.
function written_decimal(x::AbstractFloat)
    x isa Float64 || throw(
        ArgumentError(
            "\nThe literal `$(repr(x))` is not a decimal, because it is not a\n" *
            "`Float64`.  Write it as a ratio of whole numbers instead.\n" *
            "See the docstring of `@decimals`.",
        ),
    )
    # The shortest decimal that gives `x` back is the one that was typed, if it has no
    # more digits than a `Float64` holds.
    text = string(abs(x))
    mantissa, exponent = occursin('e', text) ? split(text, 'e') : (text, "0")
    whole, fraction = split(mantissa, '.')
    digits = whole * fraction
    length(strip(digits, '0')) ≤ 15 || throw(
        ArgumentError(
            "\nA decimal literal should have at most 15 significant digits,\n" *
            "because a longer one is rounded when it is read.  Write it\n" *
            "as a ratio of whole numbers instead.\n" *
            "Got `$x`.\n" *
            "See the docstring of `@decimals`.",
        ),
    )
    power = parse(Int, exponent) - length(fraction)
    ratio = parse(BigInt, digits) * big(10)^max(power, 0)//big(10)^max(-power, 0)
    max(numerator(ratio), denominator(ratio)) ≤ typemax(Int) || throw(
        ArgumentError(
            "\nA decimal literal should be a ratio of whole numbers that\n" *
            "fit in an `Int`.  Write a larger one as a smaller decimal\n" *
            "times a power of ten.\n" *
            "Got `$x`.\n" *
            "See the docstring of `@decimals`.",
        ),
    )
    return Rational{Int}(x < 0 ? -ratio : ratio)
end

# The error that refuses a decimal, with where it stands and what to write.
function refusal(x::AbstractFloat, line)
    place = line isa LineNumberNode ? " at $(basename(string(line.file))):$(line.line)" : ""
    return ArgumentError(
        "\nA decimal literal is not allowed in a formula, where a\n" *
        "number is written exactly.  Write a whole number or a ratio\n" *
        "of whole numbers, as in `53 / 10` for `5.3`, or put\n" *
        "`@decimals` in front of a formula that its paper prints with\n" *
        "decimals.\n" *
        "Got `$(repr(x))`$place.\n" *
        "See the docstring of `@decimals`.",
    )
end
