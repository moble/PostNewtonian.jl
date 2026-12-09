# `@pn_reference`, `iscompatible`, and `check_reference`.

"""
    @pn_reference module Name
        ⋮
    end

Make a reference module: the module of one paper, named by its BibTeX key, in which each
formula is typed as the paper prints it.  The vocabulary, the package's own expressions, and
the rates of a scheme are written in modules of the same kind.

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

# The domain

Every reference module defines `iscompatible(binary, approximation)`, which says where its
formulas can be correctly applied.

  - It is a conjunction of the restrictions on the binary, such as [`isnoneccentric`](@ref)
    and [`isspinaligned`](@ref), and of the conventions on which the formulas depend, as in
    `coordinates(approximation) isa Harmonic`.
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
macro pn_reference(expression)
    Meta.isexpr(expression, :module) || throw(
        ArgumentError(
            "\n`@pn_reference` should be applied to a module, as in\n" *
            "`@pn_reference module Name … end`.\n" *
            "See the docstring of `@pn_reference`.",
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
                "\nThe reference module `$name` is defined twice.\n" *
                "See the docstring of `@pn_reference`.",
            ),
        )
        return esc(quote
            Core.eval($name, $(QuoteNode(Expr(:toplevel, statements...))))
            $mark
        end)
    end
    block = Expr(:block, prelude(name).args..., statements..., mandatory_domain(name))
    bare = Expr(:module, expression.args[1:(end - 3)]..., false, name, block)
    return esc(Expr(:toplevel, Expr(:public, name), bare, mark))
end

# Whether the package is being precompiled, where a module that exists already can only be
# a name that is used twice.
precompiling() = ccall(:jl_generating_output, Cint, ()) == 1

# What a reference module has in place of `using Base`.  The names that a module extends
# with methods of its own are imported by name: a power of `1/c`, the name of an order, and
# a complete order.  `iscompatible` is not among them, because each module defines its own.
# The statements are kept as text, because ExplicitImports would take a quoted `using` for
# an import of the package's own.
const PRELUDE = Meta.parseall("""
    using Base: Base, @doc, @raw_str, π, im, eltype
    using PostNewtonian: PostNewtonian
    using PostNewtonian.PNBase
    using PostNewtonian: γₑ, ζ
    using PostNewtonian: @variable, @pn_expression, @pn_expansion, @decimals
    using PostNewtonian: @pn_reference
    using PostNewtonian: PNExpansionVariable, terms
    import PostNewtonian: c⁻¹exponent, order_name, complete_order
    using PostNewtonian: Binary
    using PostNewtonian: GenericSpins, AlignedSpins, NoSpins, AnyOrbit, Bound, Circular
    using PostNewtonian: isnonspinning, isspinaligned, isnoneccentric, isbound
    using PostNewtonian: isquasicircular, isquasispherical
    using PostNewtonian: coordinates, Harmonic, ADM
    using PostNewtonian: spin_variables, ConservedNormCovariant, CanonicalNewtonWigner
    """)

# The first statements of a reference module: the imports, and then the module's own `eval`
# and `include`, which check what they are given, because `@pn_reference` does not see code
# that arrives through them.
function prelude(name::Symbol)
    own = quote
        eval(expression) = Core.eval($name, $checked(expression))
        # ExplicitImports reads a one-argument call of `include` as the inclusion of a file.
        $(:include)(path::Base.AbstractString) = Base.include($checked, $name, path)
        function include(mapexpr::Base.Function, path::Base.AbstractString)
            return Base.include(expression -> $checked(mapexpr(expression)), $name, path)
        end
    end
    return Expr(:block, PRELUDE.args..., own.args...)
end

# The last statement of a reference module, which is an error unless the module has stated
# its domain or imported that of another.
function mandatory_domain(name::Symbol)
    message =
        "\nThe reference module `$name` does not define where\n" *
        "its formulas are correct.  Every reference module must\n" *
        "define a function `iscompatible(binary, approximation)` for\n" *
        "that, or import the function of its parent.\n" *
        "See the docstring of `@pn_reference`, and \"How a formula is\n" *
        "evaluated\" in the Design section of the documentation."
    return :($isdefined($name, :iscompatible) || $throw($ArgumentError($message)))
end

# The statements of a reference module's body as they are evaluated.
function checked_statements(body::Expr, line)
    return map(body.args) do statement
        statement isa LineNumberNode && (line = statement)
        return checked(statement, line)
    end
end

# One statement of a reference module.  A module inside becomes a reference module as well,
# so that the macro reaches everything inside, and is checked when it is made.  In every
# other statement a decimal that `@decimals` does not allow is an error, and so are a test
# item, which the test runner would never find there, and a `using`.
checked(statement) = checked(statement, nothing)
function checked(statement, line)
    if Meta.isexpr(statement, :module)
        again = GlobalRef(@__MODULE__, Symbol("@pn_reference"))
        return Expr(:macrocall, again, something(line, LineNumberNode(0)), statement)
    elseif Meta.isexpr(statement, :macrocall) && Meta.isexpr(statement.args[end], :module)
        # A module with a docstring in front, or one that has `@pn_reference` already.
        ismacro(statement, Symbol("@pn_reference")) && return statement
        inside = checked(statement.args[end], line)
        return Expr(:macrocall, statement.args[1:(end - 1)]..., inside)
    end
    test = misplaced_test(statement)
    test === nothing || throw(
        ArgumentError(
            "\nThe test item $(repr(test.args[3])) is inside a reference module,\n" *
            "where the test runner does not look, so it would never run.\n" *
            "Put it below the `end` of the module, in the same file.\n" *
            "See the docstring of `@pn_reference`.",
        ),
    )
    brought = written_using(statement)
    brought === nothing || throw(
        ArgumentError(
            "\nA reference module brings in a name from another module with\n" *
            "`import`, as in `import ..PNVariables: x`.  A `using` is\n" *
            "refused there, because a definition under a name that it\n" *
            "brought in would not give that quantity a formula.\n" *
            "Got `$brought`.\n" *
            "See the docstring of `@pn_reference`.",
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
empty for a module that keeps it.

The test item that follows a module calls this with sample binaries, some inside the domain
of the module and some outside.  Three things are checked: every formula of the module
evaluates on a sample inside the domain; a sample outside the domain raises
[`IncompatibleBinary`](@ref); and the values agree across number types, one of which cannot
be combined with a floating-point number, so a formula that passes has rounded nothing.
"""
function check_reference end
