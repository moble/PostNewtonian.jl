# `@formulas`, `iscompatible`, and `check_reference`.

"""
    @formulas module Name
        ⋮
    end

Make a formula module: a module in which formulas are written, with exact arithmetic and a
stated domain.  [`@variable`](@ref) and [`@pn_expression`](@ref) can be used only inside a
formula module.  A *reference module* is the formula module of one paper, named by its
BibTeX key, in which each formula is typed as the paper prints it.  The vocabulary, the
package's own expressions, the rates of a scheme, and the variables that the file of a state
supplies are written in formula modules as well.

The module is a [`baremodule`](@extref Julia :jl:keyword:`baremodule`), with some very basic
imports.  For example, multiplication and division are redefined to use exact arithmetic, so
that `35 / 12` is a rational and `4π` stays exact until it operates on a number from the
binary.  But this also means that the module will not define most standard functions, like
`sin` and `cos`.  If you need those, you can import them — or submit a pull request adding
them to the default imports for this macro.  A name from another module is brought in with
`import`, under which a definition gives that quantity a formula, and `using` is an error.
A decimal literal anywhere in the module is an error unless [`@decimals`](@ref) allows it,
and so is a test item, which would never run there; the tests of a paper stand below the
`end` of its module.

The default imports include the predicates in which a domain is written, such as
[`isnoneccentric`](@ref) and [`isharmonic`](@ref), and four names that many formulas use:
`c` and `G` from the vocabulary, and [`swapped`](@ref) and [`aligned`](@ref).  A module that
imports one of those four names, or defines it with `@variable` or `@pn_expression`, in the
statements of its body, and not in a file that it includes, keeps its own; any other
definition under one of them is an error.  Inside the package, a module that is made before
one of them exists is made without it: the vocabulary defines `c` and `G`, and the formula
modules of the states come before `swapped` and `aligned` are declared.

# The domain

Every formula module defines `iscompatible(binary, approximation)`, which says where its
formulas can be correctly applied.

  - It is a conjunction of the restrictions on the binary, such as [`isnoneccentric`](@ref)
    and [`isspinaligned`](@ref), and of the conventions on which the formulas depend, as in
    [`isharmonic`](@ref)`(approximation)`.
  - It depends only on the types of the binary and of the approximation, and never on the
    values that the binary stores.  A condition on values, such as a limit on the
    inclination of a spin, is stated in the documentation of the module's domain and is not
    checked.
  - Every formula of the module checks it first, and raises [`IncompatibleBinary`](@ref)
    outside it.  The check is settled when the code is compiled, so it should compile away.
  - A module that does not define it produces an error when the module is loaded.
  - If different parts of the same paper apply to different domains, each part can be
    created as a sub-submodule, defining its own `iscompatible` or importing that of the
    submodule.
"""
macro formulas(expression)
    Meta.isexpr(expression, :module) || throw(
        ArgumentError(
            "\n`@formulas` should be applied to a module, as in\n" *
            "`@formulas module Name … end`.\n" *
            "See the docstring of `@formulas`.",
        ),
    )
    # The name and the body are counted from the end, because a later Julia puts the
    # version of its syntax in front of the other arguments of a module expression.
    name, body = expression.args[end - 1], expression.args[end]
    statements = checked_statements(body, __source__)
    mark = :(Core.@__doc__ $name)
    if isdefined(__module__, name)
        # An edited file is being evaluated again, and the module stays the same object.
        precompiling() && throw(
            ArgumentError(
                "\nThe formula module `$name` is defined twice.\n" *
                "See the docstring of `@formulas`.",
            ),
        )
        return esc(quote
            Core.eval($name, $(QuoteNode(Expr(:toplevel, statements...))))
            $mark
        end)
    end
    block = Expr(:block, prelude(name, body).args..., statements..., mandatory_domain(name))
    bare = Expr(:module, expression.args[1:(end - 3)]..., false, name, block)
    return esc(Expr(:toplevel, Expr(:public, name), bare, mark))
end

# Whether the package is being precompiled, where a module that exists already can only be
# a name that is used twice.
precompiling() = ccall(:jl_generating_output, Cint, ()) == 1

# What a formula module has in place of `using Base`.  The names that a module extends
# with methods of its own are imported by name: a power of `1/c`, the name of an order, a
# complete order, and the power of the total mass in a unit.  `iscompatible` is not among
# them, because each module defines its own.
# The statements are kept as text, because ExplicitImports would take a quoted `using` for
# an import of the package's own.
const PRELUDE = Meta.parseall("""
    using Base: Base, @doc, @raw_str, π, im, eltype
    using PostNewtonian: PostNewtonian
    using PostNewtonian.PNBase
    using PostNewtonian: γₑ, ζ
    using PostNewtonian: @variable, @pn_expression, @pn_expansion, @decimals
    using PostNewtonian: @formulas
    using PostNewtonian: PNExpansionVariable, terms
    import PostNewtonian: c⁻¹exponent, order_name, complete_order, mass_dimension
    using PostNewtonian: @order_name
    using PostNewtonian: Binary
    using PostNewtonian: GenericSpins, AlignedSpins, NoSpins
    using PostNewtonian: AnyOrbit, Bound, NoneccentricOrbit
    using PostNewtonian: isnonspinning, isspinaligned, isnoneccentric, isbound
    using PostNewtonian: isquasicircular, isquasispherical
    using PostNewtonian: coordinates, Harmonic, ADM, isharmonic, isadm
    using PostNewtonian: spin_variables, ConservedNormCovariant, CanonicalNewtonWigner
    using PostNewtonian: isconservednormcovariant, iscanonicalnewtonwigner
    """)

# The names that a formula module imports only if they exist when it is made, with the
# path of the module of each; Julia warns of an import of a name that does not exist yet.
const LATER_NAMES = [
    (:PNVariables,) => :c, (:PNVariables,) => :G, () => :swapped, () => :aligned
]

# The first statements of a formula module: the imports, and then the module's own `eval`
# and `include`, which check what they are given, because `@formulas` does not see code
# that arrives through them.
function prelude(name::Symbol, body::Expr)
    own = quote
        eval(expression) = Core.eval($name, $checked(expression))
        # ExplicitImports reads a one-argument call of `include` as the inclusion of a file.
        $(:include)(path::Base.AbstractString) = Base.include($checked, $name, path)
        function include(mapexpr::Base.Function, path::Base.AbstractString)
            return Base.include(expression -> $checked(mapexpr(expression)), $name, path)
        end
    end
    return Expr(:block, PRELUDE.args..., later_imports(body)..., own.args...)
end

# The imports of those of `LATER_NAMES` that exist now and that the body neither defines
# nor imports.  A module's own definition or import of such a name would conflict with an
# import of the package's.
function later_imports(body::Expr)
    own = own_names(body)
    imports = Expr[]
    for (path, name) ∈ LATER_NAMES
        source = package_module(path)
        if source !== nothing && isdefined(source, name) && name ∉ own
            from = Expr(:., nameof(@__MODULE__), path...)
            push!(imports, Expr(:using, Expr(:(:), from, Expr(:., name))))
        end
    end
    return imports
end

# The module of the package at the end of `path`, or `nothing` if it does not exist yet.
function package_module(path)
    mod = @__MODULE__
    for part ∈ path
        isdefined(mod, part) || return nothing
        mod = getglobal(mod, part)
    end
    return mod
end

# The names that the statements of a module's body bring in with `import` or define with
# `@variable` or `@pn_expression`, with or without a docstring in front.  A file that the
# body includes is not read.
function own_names(body::Expr)
    names = Set{Symbol}()
    for statement ∈ body.args
        if ismacro(statement, Symbol("@doc"))
            statement = statement.args[end]
        end
        if Meta.isexpr(statement, :import)
            foreach(path -> add_imported!(names, path), statement.args)
        elseif ismacro(statement, Symbol("@variable")) ||
            ismacro(statement, Symbol("@pn_expression"))
            name = quantity_name(statement.args[end])
            name === nothing || push!(names, name)
        end
    end
    return names
end

# `import A: b, c as d` brings in `b` and `d`, `import A.b` brings in `b`, and
# `import A as B` brings in `B`.
add_imported!(names, path) = names
function add_imported!(names, path::Expr)
    if path.head === :(:)
        foreach(item -> add_imported!(names, item), path.args[2:end])
    elseif path.head === :as
        push!(names, path.args[2])
    elseif path.head === :. && path.args[end] isa Symbol
        push!(names, path.args[end])
    end
    return names
end

# The name of the quantity that the target of a definition names, as in `x`, `x = formula`,
# `x::Kind`, `x, ascii_name`, `h[ℓ, m]`, or `x(binary::SomeBinary)`, or `nothing`.
quantity_name(target::Symbol) = target
quantity_name(target) = nothing
function quantity_name(target::Expr)
    target.head ∈ (:(=), :tuple, :(::), :ref, :call) || return nothing
    return quantity_name(target.args[1])
end

# The last statement of a formula module, which is an error unless the module has stated
# its domain or imported that of another.
function mandatory_domain(name::Symbol)
    message =
        "\nThe formula module `$name` does not define where\n" *
        "its formulas are correct.  Every formula module must define\n" *
        "a function `iscompatible(binary, approximation)` for that,\n" *
        "or import the function of its parent.\n" *
        "See the docstring of `@formulas`, and \"How a formula is\n" *
        "evaluated\" in the Design section of the documentation."
    return :($isdefined($name, :iscompatible) || $throw($ArgumentError($message)))
end

# The statements of a formula module's body as they are evaluated.
function checked_statements(body::Expr, line)
    return map(body.args) do statement
        statement isa LineNumberNode && (line = statement)
        return checked(statement, line)
    end
end

# One statement of a formula module.  A module inside becomes a formula module as well, so
# that the macro reaches everything inside, and is checked when it is made.  In every other
# statement a decimal that `@decimals` does not allow is an error, and so are a test item,
# which the test runner would never find there, and a `using`.
checked(statement) = checked(statement, nothing)
function checked(statement, line)
    if Meta.isexpr(statement, :module)
        again = GlobalRef(@__MODULE__, Symbol("@formulas"))
        return Expr(:macrocall, again, something(line, LineNumberNode(0)), statement)
    elseif Meta.isexpr(statement, :macrocall) && Meta.isexpr(statement.args[end], :module)
        # A module with a docstring in front, or one that has `@formulas` already.
        ismacro(statement, Symbol("@formulas")) && return statement
        inside = checked(statement.args[end], line)
        return Expr(:macrocall, statement.args[1:(end - 1)]..., inside)
    end
    test = misplaced_test(statement)
    test === nothing || throw(
        ArgumentError(
            "\nThe test item $(repr(test.args[3])) is inside a formula module,\n" *
            "where the test runner does not look, so it would never run.\n" *
            "Put it below the `end` of the module, in the same file.\n" *
            "See the docstring of `@formulas`.",
        ),
    )
    brought = written_using(statement)
    brought === nothing || throw(
        ArgumentError(
            "\nA formula module brings in a name from another module with\n" *
            "`import`, as in `import ..PNVariables: x`.  A `using` is\n" *
            "refused there, because a definition under a name that it\n" *
            "brought in would not give that quantity a formula.\n" *
            "Got `$brought`.\n" *
            "See the docstring of `@formulas`.",
        ),
    )
    return exact(statement, line, false)
end

# The first `using` written inside an expression, or `nothing`.  Quoted code is not read.
written_using(x) = nothing
function written_using(ex::Expr)
    ex.head === :using && return ex
    ex.head === :quote && return nothing
    for argument ∈ ex.args
        found = written_using(argument)
        found === nothing || return found
    end
    return nothing
end

# The first test item written inside an expression, or `nothing`.
misplaced_test(x) = nothing
function misplaced_test(ex::Expr)
    tests = (Symbol("@testitem"), Symbol("@testsnippet"), Symbol("@testmodule"))
    any(test -> ismacro(ex, test), tests) && return ex
    for argument ∈ ex.args
        found = misplaced_test(argument)
        found === nothing || return found
    end
    return nothing
end

"""
    check_reference(reference, samples...)

A list of the ways in which the reference module `reference` fails its contract, which is
empty for a module that upholds it.

The test item that follows a module calls this with sample binaries, some inside the domain
of the module and some outside.  Three things are checked: every formula of the module
evaluates on a sample inside the domain; a sample outside the domain raises
[`IncompatibleBinary`](@ref); and the values agree across number types, one of which cannot
be combined with a floating-point number, so a formula that passes has rounded nothing.
"""
function check_reference end
