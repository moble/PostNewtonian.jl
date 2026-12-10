# The parts of `src/` load in a fixed order, and each may use only what loads before it.
# These tests read the source as text and report every place where that rule is broken.

@testmodule Boundaries begin
    # The rules of the layout of `src/` that can be checked by reading the source, without
    # loading it.  `problems(src)` reads the package whose main file is
    # `src/PostNewtonian.jl` and returns one line of text for each breach of the contract,
    # so that an empty list means that every rule holds.
    #
    # A *part* of the source is a directory directly under `src/`, written with a slash, as
    # in `"arithmetic/"`, or a file directly under it, as in `"GWFrames.jl"`.  The parts are
    # ranked by the order in which the main file first includes them.

    const MAIN = "PostNewtonian.jl"

    # Nothing is named for a miscellany, in any mix of capitals.
    const MISCELLANIES = ["utilities", "utils", "misc", "helpers", "common"]

    # A call of one of these macros writes a formula, and formulas belong only in these parts.
    const FORMULA_MACROS = Symbol.([
        "@variable", "@pn_expression", "@pn_expansion", "@formulas", "@decimals"
    ])
    const FORMULA_PARTS = [
        "variables/", "binaries/", "references/", "pn_expressions/", "schemes/"
    ]

    # The packages of the solver, which no part before this one may name.
    const SOLVER_PACKAGES = [
        :SciMLBase, :DiffEqBase, :OrdinaryDiffEq, :OrdinaryDiffEqCore, :OrdinaryDiffEqVerner
    ]
    const FIRST_SOLVER_PART = "evolution/"

    function part(path)
        components = splitpath(path)
        return length(components) > 1 ? components[1] * "/" : path
    end

    # A test item and its kin run after the package has loaded, so what they define and use
    # belongs to no part, and they are removed before the source is read.
    const TEST_MACROS = Symbol.(["@testitem", "@testsnippet", "@testmodule"])
    without_tests(ex) = ex
    function without_tests(ex::Expr)
        is_test(arg) = Meta.isexpr(arg, :macrocall) && arg.args[1] ∈ TEST_MACROS
        return Expr(ex.head, (without_tests(arg) for arg ∈ ex.args if !is_test(arg))...)
    end

    function parsed(src, path)
        text = read(joinpath(src, path), String)
        return text, without_tests(Meta.parseall(text; filename=path))
    end

    # Calls `f` on `ex` and on every expression inside it.
    function walk(f, ex)
        f(ex)
        if ex isa Expr
            for arg ∈ ex.args
                walk(f, arg)
            end
        end
        return nothing
    end

    # The files in the order in which they are included, starting from the main file, with
    # each path relative to `src`.  An `include` is resolved relative to the including file.
    function included_files!(problems, src)
        order = String[]
        visit!(order, problems, src, MAIN)
        return order
    end

    function visit!(order, problems, src, path)
        _, ast = parsed(src, path)
        walk(ast) do ex
            if Meta.isexpr(ex, :call) && ex.args[1] === :include && ex.args[end] isa String
                child = normpath(joinpath(dirname(path), ex.args[end]))
                if !isfile(joinpath(src, child))
                    push!(problems, "$path includes $child, which does not exist")
                elseif child ∈ order
                    push!(problems, "$child is included twice")
                else
                    push!(order, child)
                    visit!(order, problems, src, child)
                end
            end
        end
        return nothing
    end

    # The name that a signature or the head of a type defines, or `nothing` where it adds a
    # method to a function from elsewhere, as `Base.show(…) = …` does, or to a callable
    # object, as `(q::Quantity)(binary) = …` does.
    defined_name(ex::Symbol) = ex
    defined_name(ex) = nothing
    function defined_name(ex::Expr)
        if ex.head ∈ (:call, :curly, :where, :<:)
            return defined_name(ex.args[1])
        elseif ex.head === :(::) && Meta.isexpr(ex.args[1], (:call, :where))
            return defined_name(ex.args[1])  # a signature with its return type
        end
        return nothing
    end

    # The name of the quantity that `@variable` or `@pn_expression` defines, from the left
    # side of the definition: `x`, `x::PNExpansionVariable{2}`, `h[ℓ, m]`, or a formula for
    # one kind of binary, `R(binary::Binary{<:Quasicircular})`.
    quantity_name(ex::Symbol) = ex
    quantity_name(ex) = nothing
    function quantity_name(ex::Expr)
        return ex.head ∈ (:(::), :ref, :call) ? quantity_name(ex.args[1]) : nothing
    end

    # The second name that the label of an equation gives a quantity: `Eq_4_6` for the
    # keyword `eq="4_6"` in front of a definition.
    label_name(ex) = nothing
    function label_name(ex::Expr)
        is_label = ex.head === :(=) && ex.args[1] === :eq && ex.args[2] isa String
        return is_label ? Symbol("Eq_", ex.args[2]) : nothing
    end

    # The names that the statements at the top level of a file define, including those at
    # the top level of a module inside it.  A name may be defined in several parts, as a
    # function is extended; the earliest part owns it.
    function defined_names(ex)
        names = Symbol[]
        add_definitions!(names, ex)
        return names
    end

    add_name!(names, name::Symbol) = push!(names, name)
    add_name!(names, name) = names

    add_definitions!(names, ex) = nothing
    function add_definitions!(names, ex::Expr)
        h = ex.head
        if h ∈ (:toplevel, :block)
            foreach(arg -> add_definitions!(names, arg), ex.args)
        elseif h === :module
            add_name!(names, ex.args[end - 1])
            add_definitions!(names, ex.args[end])
        elseif h ∈ (:function, :macro)
            name = defined_name(ex.args[1])
            add_name!(names, h === :macro && name isa Symbol ? Symbol("@", name) : name)
        elseif h === :(=) && (
            ex.args[1] isa Symbol ||
            Meta.isexpr(ex.args[1], :call) ||
            Meta.isexpr(ex.args[1], :where)
        )
            add_name!(names, defined_name(ex.args[1]))
        elseif h === :const
            add_definitions!(names, ex.args[1])
        elseif h === :struct
            add_name!(names, defined_name(ex.args[2]))
        elseif h ∈ (:abstract, :primitive)
            add_name!(names, defined_name(ex.args[1]))
        elseif h === :macrocall
            macro_name = ex.args[1]
            arguments = filter(arg -> !(arg isa LineNumberNode), ex.args[2:end])
            if macro_name ∈ (Symbol("@variable"), Symbol("@pn_expression")) &&
                !isempty(arguments)
                # The definition is the last argument, and a label may stand in front of it.
                definition = arguments[end]
                lhs = Meta.isexpr(definition, :(=)) ? definition.args[1] : definition
                for item ∈ (Meta.isexpr(lhs, :tuple) ? lhs.args : [lhs])
                    add_name!(names, quantity_name(item))
                end
                for keyword ∈ arguments[1:(end - 1)]
                    add_name!(names, label_name(keyword))
                end
            else
                # A docstring, `@formulas`, or another macro around a definition.
                foreach(arg -> add_definitions!(names, arg), arguments)
            end
        end
        return nothing
    end

    # The names that a file uses where a local variable would rarely stand: as the function
    # of a call, as a macro, in a type, and in an `import` or `using`.  Bare names elsewhere
    # are not collected, because a local variable named like a quantity, such as `x`, is
    # common and would be mistaken for the quantity.  A name in front of a dot is collected
    # by `named_modules`, and it counts as a use only where it is the name of a module.
    function used_names(ast)
        names = Set{Symbol}()
        add_used_names!(names, ast, Set{Symbol}())
        return names
    end

    # `arguments` is the set of the arguments of the methods around `ex`, and of the type
    # parameters of the methods, the structs, and the `where` clauses around it.  A call of
    # an argument, as in `apply(q, x) = q(x)`, calls whatever was passed, and does not name
    # anything of the package, even where a later part defines a `q`.  A type parameter, as
    # the `R` of `f(r::R) where {R}`, is local in the same way.
    add_used_names!(names, ex, arguments) = nothing
    function add_used_names!(names, ex::Expr, arguments)
        if is_method(ex)
            arguments = add_arguments!(copy(arguments), ex.args[1])
        elseif ex.head === :struct
            arguments = add_parameters!(copy(arguments), ex.args[2])
        elseif ex.head === :where
            arguments = foldl(add_parameter!, ex.args[2:end]; init=copy(arguments))
        end
        if ex.head === :call && ex.args[1] isa Symbol
            ex.args[1] ∈ arguments || push!(names, ex.args[1])
            if ex.args[1] ∈ (:isa, :<:, :>:) && length(ex.args) == 3
                add_type_names!(names, ex.args[3], arguments)
            end
        elseif ex.head === :macrocall && ex.args[1] isa Symbol
            push!(names, ex.args[1])
        elseif ex.head === :(::)
            add_type_names!(names, ex.args[end], arguments)
        elseif ex.head ∈ (:curly, :<:, :>:, :where)
            foreach(arg -> add_type_names!(names, arg, arguments), ex.args)
        elseif ex.head ∈ (:using, :import)
            foreach(path -> add_import_names!(names, path), ex.args)
        end
        foreach(arg -> add_used_names!(names, arg, arguments), ex.args)
        return nothing
    end

    # Whether an expression defines a method: `function f(x) … end`, `f(x) = …`, the same
    # with a return type or a `where`, or `x -> …`.
    function is_method(ex::Expr)
        ex.head ∈ (:function, :->) && return true
        ex.head === :(=) || return false
        signature = ex.args[1]
        Meta.isexpr(signature, :(::), 2) && (signature = signature.args[1])
        return Meta.isexpr(signature, (:call, :where))
    end

    # The arguments that a signature binds.  The function itself is one of them only where
    # it is written as an argument, as the `q` of `(q::Quantity)(binary) = …` is.
    add_arguments!(names, ex) = names
    add_arguments!(names, ex::Symbol) = push!(names, ex)
    function add_arguments!(names, ex::Expr)
        if ex.head === :call
            ex.args[1] isa Symbol || add_arguments!(names, ex.args[1])
            foreach(arg -> add_arguments!(names, arg), ex.args[2:end])
        elseif ex.head ∈ (:tuple, :parameters)
            foreach(arg -> add_arguments!(names, arg), ex.args)
        elseif ex.head === :where
            add_arguments!(names, ex.args[1])
            foreach(parameter -> add_parameter!(names, parameter), ex.args[2:end])
        elseif ex.head ∈ (:kw, :...) || Meta.isexpr(ex, :(::), 2)
            add_arguments!(names, ex.args[1])
        end
        return names
    end

    # The type parameters that the head of a struct binds, as the `T` of
    # `struct S{T<:Real} <: A`.
    add_parameters!(names, ex) = names
    function add_parameters!(names, ex::Expr)
        ex.head === :<: && return add_parameters!(names, ex.args[1])
        ex.head === :curly && foldl(add_parameter!, ex.args[2:end]; init=names)
        return names
    end

    # One type parameter, alone or with a bound, as `T` or `T<:Real`.
    add_parameter!(names, ex) = names
    add_parameter!(names, ex::Symbol) = push!(names, ex)
    function add_parameter!(names, ex::Expr)
        ex.head ∈ (:<:, :>:) && add_parameter!(names, ex.args[1])
        return names
    end

    # The names in a type, apart from the type parameters in `bound`.
    add_type_names!(names, ex, bound) = nothing
    add_type_names!(names, ex::Symbol, bound) = ex ∈ bound || push!(names, ex)
    function add_type_names!(names, ex::Expr, bound)
        if ex.head ∈ (:curly, :<:, :>:, :where, :(::))
            foreach(arg -> add_type_names!(names, arg, bound), ex.args)
        elseif ex.head === :. && ex.args[1] isa Symbol
            push!(names, ex.args[1])
        end
        return nothing
    end

    # `import A.B: c, d` names the module `A` and the names `c` and `d`.
    add_import_names!(names, ex) = nothing
    function add_import_names!(names, ex::Expr)
        if ex.head === :(:)
            foreach(arg -> add_import_names!(names, arg), ex.args)
        elseif ex.head === :.
            for name ∈ ex.args
                name isa Symbol && name !== :. && push!(names, name)
            end
        elseif ex.head === :as
            add_import_names!(names, ex.args[1])
        end
        return nothing
    end

    # The names that a file brings in from another package, as in `import Random: rand` or
    # `import Random.rand`.  A method added to such a name does not define it.
    function imported_names(ast)
        names = Set{Symbol}()
        walk(ast) do ex
            Meta.isexpr(ex, (:using, :import)) || return nothing
            if Meta.isexpr(ex.args[1], :(:))
                from_this_package(ex.args[1].args[1]) && return nothing
                foreach(item -> add_imported_name!(names, item), ex.args[1].args[2:end])
            elseif ex.head === :import
                foreach(ex.args) do item
                    from_this_package(item) || add_imported_name!(names, item)
                end
            end
            return nothing
        end
        return names
    end

    # Whether the path of an `import` begins in this package: with a dot, as in
    # `import ..Paper: E`, or with the package's own name.  Such an import names something
    # that a part of this package defines, so it is a use, and the name keeps its owner.
    from_this_package(path) = false
    function from_this_package(path::Expr)
        path.head === :as && return from_this_package(path.args[1])
        path.head === :. || return false
        return path.args[1] === :. || path.args[1] === Symbol(splitext(MAIN)[1])
    end

    add_imported_name!(names, item) = names
    function add_imported_name!(names, item::Expr)
        if item.head === :as
            push!(names, item.args[2])
        elseif item.head === :. && item.args[end] isa Symbol
            push!(names, item.args[end])
        end
        return names
    end

    # The names of the modules that a file defines, at its top level or inside another.
    function defined_modules(ast)
        modules = Set{Symbol}()
        walk(ast) do ex
            Meta.isexpr(ex, :module) && add_name!(modules, ex.args[end - 1])
            return nothing
        end
        return modules
    end

    # Every name in front of a dot: a module named in an `import`, in a `using`, or in front
    # of a qualified name, and also a local variable whose field is read.
    function named_modules(ast)
        modules = Set{Symbol}()
        walk(ast) do ex
            if Meta.isexpr(ex, :.) && ex.args[1] isa Symbol
                push!(modules, ex.args[1])
            end
            return nothing
        end
        return modules
    end

    function macros_called(ast)
        called = Set{Symbol}()
        walk(ast) do ex
            Meta.isexpr(ex, :macrocall) &&
                ex.args[1] isa Symbol &&
                push!(called, ex.args[1])
            return nothing
        end
        return called
    end

    begins_with_comment(text) = startswith(lstrip(text), "#")

    # One line of text for each breach of the rules of the layout, in the package whose main
    # file is `src/PostNewtonian.jl`.
    function problems(src)
        found = String[]

        files = included_files!(found, src)
        for (root, _, names) ∈ walkdir(src), name ∈ names
            path = relpath(joinpath(root, name), src)
            if endswith(path, ".jl") && path != MAIN && path ∉ files
                push!(found, "$path is not included")
            end
        end

        # The parts in the order in which they are first included, and each part's files
        # included together, so that the order of the parts is well defined.
        parts = String[]
        previous = ""
        for path ∈ files
            p = part(path)
            if p != previous
                if p ∈ parts
                    push!(found, "$p is included in pieces, around another part")
                else
                    push!(parts, p)
                end
            end
            previous = p
        end
        rank = Dict(p => i for (i, p) ∈ enumerate(parts))

        for path ∈ files, component ∈ splitpath(path)
            if lowercase(splitext(component)[1]) ∈ MISCELLANIES
                push!(found, "$path is named for a miscellany")
            end
        end

        texts = Dict{String,String}()
        asts = Dict{String,Any}()
        for path ∈ files
            texts[path], asts[path] = parsed(src, path)
        end

        for path ∈ files
            begins_with_comment(texts[path]) ||
                push!(found, "$path does not begin with a comment that says what it holds")
        end

        # Each name belongs to the earliest part that defines it.  A name that any file
        # imports from another package belongs to that package, because an import holds in
        # the whole module and a method added to it defines nothing new.  A function of
        # `Base` that is extended with its module in front, as in `Base.show(…) = …`, is not
        # a definition either; one defined without its module is a new function of the
        # package.
        imported = union(Set{Symbol}(), (imported_names(asts[path]) for path ∈ files)...)
        owner = Dict{Symbol,String}()
        for path ∈ files, name ∈ defined_names(asts[path])
            name ∈ imported && continue
            if !haskey(owner, name) || rank[part(path)] < rank[owner[name]]
                owner[name] = part(path)
            end
        end
        # A name in front of a dot is a use only where it is the name of a module of the
        # package, because the field of a local variable is written in the same way.
        modules = union(Set{Symbol}(), (defined_modules(asts[path]) for path ∈ files)...)
        for path ∈ files
            used = union(used_names(asts[path]), named_modules(asts[path]) ∩ modules)
            for name ∈ sort!(collect(used))
                if haskey(owner, name) && rank[owner[name]] > rank[part(path)]
                    push!(
                        found,
                        "$path uses `$name`, which belongs to $(owner[name]), a later part",
                    )
                end
            end
        end

        for path ∈ files
            part(path) ∈ FORMULA_PARTS && continue
            for m ∈ sort!(collect(macros_called(asts[path]) ∩ FORMULA_MACROS))
                push!(found, "$path calls `$m`, but no formula belongs in $(part(path))")
            end
        end

        solver_rank = get(rank, FIRST_SOLVER_PART, length(parts) + 1)
        for path ∈ files
            rank[part(path)] < solver_rank || continue
            for m ∈ sort!(collect(named_modules(asts[path]) ∩ SOLVER_PACKAGES))
                push!(
                    found, "$path names the solver's package $m, before $FIRST_SOLVER_PART"
                )
            end
        end

        return found
    end
end

@testitem "Source keeps the boundaries of its layout" setup = [Boundaries] begin
    # Each part of `src/` has a boundary, which the main file states above its `include`s,
    # and the parts are included in an order in which each uses only the parts before it.
    # This item checks every rule of the layout that can be checked by reading the source:
    # that every file is included once, and each part's files together; that every file
    # begins with a comment that says what it holds; that nothing is named for a miscellany;
    # that no part uses a name which a later part defines; that formulas are written only in
    # the parts that hold them; and that no part before `evolution/` names the solver.
    #
    # A failure prints each breach as one line, with the file and the name.  It means that
    # code has been put where the layout has no place for it, and either the code moves or
    # the layout changes, in a step of its own.  The next item shows that each check detects
    # a single breach, and says what the checks cannot see.
    @test Boundaries.problems(joinpath(pkgdir(PostNewtonian), "src")) == String[]
end

@testitem "Check that boundaries detect each kind of breach" setup = [Boundaries] begin
    # Each check is run on a small source tree that keeps every rule, and then on copies
    # with one breach each.  A check that missed its breach would let the layout decay with
    # no error, so each breach is the smallest of its kind: one file, one name, or one call.
    #
    # The checks read the source as text and do not load it, so what they cannot see is what
    # only the loaded code reveals.  A name is collected only where a local variable would
    # rarely stand: as the function of a call, unless it is an argument of the method around
    # the call, as a macro, in a type, unless it is a type parameter there, before a dot
    # where it is the name of a module, and in an `import`.  A quantity named bare in a
    # formula, as `ℰ` is inside a formula of `pn_expressions/`, is therefore not checked,
    # and neither is a name that code builds when it runs.  Names are compared without their
    # modules, so two parts that define the same name in different modules are treated as
    # one owner, the earlier.

    function tree(files)
        src = mktempdir()
        for (path, text) ∈ files
            mkpath(dirname(joinpath(src, path)))
            write(joinpath(src, path), text)
        end
        return src
    end

    sound = Dict(
        "PostNewtonian.jl" => """
            module PostNewtonian
            include("core/types.jl")
            include("variables/Variables.jl")
            include("evolution/solve.jl")
            end
            """,
        "core/types.jl" => """
            # Types.
            abstract type Thing end
            """,
        "variables/Variables.jl" => """
            # A module of quantities.
            module Variables
            include("masses.jl")
            end
            """,
        "variables/masses.jl" => """
            # Masses.
            @variable M = M₁ + M₂
            mass(t::Thing) = M(t)
            """,
        "evolution/solve.jl" => """
            # Solving.
            import SciMLBase
            run(t::Thing) = SciMLBase.solve(t)
            """,
    )
    breach(changes) = Boundaries.problems(tree(merge(sound, changes)))
    types(line) = "# Types.\nabstract type Thing end\n$line\n"

    @test Boundaries.problems(tree(sound)) == String[]

    # A file that nothing includes, and an include of a file that does not exist.
    @test breach(Dict("core/stray.jl" => "# Stray.\n")) == ["core/stray.jl is not included"]
    with_spins = """
        # A module of quantities.
        module Variables
        include("masses.jl")
        include("spins.jl")
        end
        """
    @test breach(Dict("variables/Variables.jl" => with_spins)) ==
        ["variables/Variables.jl includes variables/spins.jl, which does not exist"]

    # A file included twice, and a part whose files are split around another part.
    twice = """
        module PostNewtonian
        include("core/types.jl")
        include("core/types.jl")
        include("variables/Variables.jl")
        include("evolution/solve.jl")
        end
        """
    @test breach(Dict("PostNewtonian.jl" => twice)) == ["core/types.jl is included twice"]
    in_pieces = """
        module PostNewtonian
        include("core/types.jl")
        include("variables/Variables.jl")
        include("core/more.jl")
        include("evolution/solve.jl")
        end
        """
    @test breach(Dict("PostNewtonian.jl" => in_pieces, "core/more.jl" => "# More.\n")) ==
        ["core/ is included in pieces, around another part"]

    # A file that does not begin with a comment, and one named for a miscellany.
    @test breach(Dict("core/types.jl" => "abstract type Thing end\n")) ==
        ["core/types.jl does not begin with a comment that says what it holds"]
    with_helpers = """
        module PostNewtonian
        include("core/types.jl")
        include("core/helpers.jl")
        include("variables/Variables.jl")
        include("evolution/solve.jl")
        end
        """
    @test breach(
        Dict("PostNewtonian.jl" => with_helpers, "core/helpers.jl" => "# Help.\n")
    ) == ["core/helpers.jl is named for a miscellany"]

    # A name used before the part that defines it, in each of the positions that are read.
    @test breach(Dict("core/types.jl" => types("f() = mass()"))) ==
        ["core/types.jl uses `mass`, which belongs to variables/, a later part"]
    @test breach(Dict("core/types.jl" => types("g(::Variables) = 1"))) ==
        ["core/types.jl uses `Variables`, which belongs to variables/, a later part"]
    @test breach(Dict("core/types.jl" => types("h() = Variables.M"))) ==
        ["core/types.jl uses `Variables`, which belongs to variables/, a later part"]

    # A call of an argument calls whatever was passed, so it is not a use of the name,
    # even where a later part defines one.  The argument may be the function itself, as
    # for an object that is called.  A call of the name anywhere else is still a use.
    @test breach(Dict("core/types.jl" => types("apply(mass, t) = mass(t)"))) == String[]
    @test breach(Dict("core/types.jl" => types("(mass::Thing)(t) = mass(t, 1)"))) ==
        String[]
    @test breach(Dict("core/types.jl" => types("f(t) = (g = mass -> mass(t); g)"))) ==
        String[]
    @test breach(Dict("core/types.jl" => types("apply(f, t) = mass(f(t))"))) ==
        ["core/types.jl uses `mass`, which belongs to variables/, a later part"]

    # A type parameter is local to its method, its struct, or its `where` clause, as an
    # argument is, so it is not a use of the name, even where a later part defines one, as
    # `M` is here.  A name in the bound of a type parameter is still a use.
    @test breach(Dict("core/types.jl" => types("f(t::M) where {M} = t"))) == String[]
    @test breach(Dict("core/types.jl" => types("struct S{M<:Real}\n    m::M\nend"))) ==
        String[]
    @test breach(Dict("core/types.jl" => types("const V = Vector{M} where {M}"))) ==
        String[]
    @test breach(Dict("core/types.jl" => types("f(t::T) where {T<:M} = t"))) ==
        ["core/types.jl uses `M`, which belongs to variables/, a later part"]

    # A name in front of a dot is a use only where it is the name of a module.  The field of
    # a local variable is written in the same way, and a local variable may have the name of
    # a quantity that a later part defines, as `M` is here.
    @test breach(Dict("core/types.jl" => types("f(M) = M.value"))) == String[]

    # A method that a later part adds to a function of `Base`, or to an imported one, does
    # not make that part the function's owner, so an earlier call of it is no breach.
    extending = """
        # Masses.
        import Quaternionic: normalize
        Base.rand(::Type{Thing}) = 1
        normalize(t::Thing) = t
        """
    @test breach(
        Dict(
            "variables/masses.jl" => extending,
            "core/types.jl" => types("f() = (rand(), normalize())"),
        ),
    ) == String[]

    # A function defined without its module in front is the package's own, even where `Base`
    # has a function of the same name, so an earlier call of it is a breach.
    @test breach(
        Dict(
            "variables/masses.jl" => "# Masses.\nwith(t::Thing; m) = t\n",
            "core/types.jl" => types("f(t) = with(t; m=1)"),
        ),
    ) == ["core/types.jl uses `with`, which belongs to variables/, a later part"]

    # A method of a callable object defines no name, so the name of its argument is not
    # taken for a definition.
    @test breach(
        Dict(
            "variables/masses.jl" => "# Masses.\n(m::Thing)(x) = x\n",
            "core/types.jl" => types("f(m) = m(1)"),
        ),
    ) == String[]

    # The label of an equation is given with the keyword `eq`, in front of the definition.
    # The quantity is defined under its own name, the label gives it the second name
    # `Eq_4_6`, and `eq` itself is not taken for a name.
    labeled(line) = breach(
        Dict(
            "variables/masses.jl" => "# Masses.\n@variable eq=\"4_6\" M = M₁ + M₂\n",
            "core/types.jl" => types(line),
        ),
    )
    @test labeled("f(t) = M(t)") ==
        ["core/types.jl uses `M`, which belongs to variables/, a later part"]
    @test labeled("f(t) = Eq_4_6(t)") ==
        ["core/types.jl uses `Eq_4_6`, which belongs to variables/, a later part"]
    @test labeled("f(t) = eq(t)") == String[]

    # A test item runs after the package has loaded, so it may use any part.
    @test breach(
        Dict("core/types.jl" => types("@testitem \"Things\" begin\n    mass(1)\nend"))
    ) == String[]

    # A part split around another part is reported once, at each return.
    in_two_pieces = """
        module PostNewtonian
        include("core/types.jl")
        include("variables/Variables.jl")
        include("core/more.jl")
        include("variables/spins.jl")
        include("evolution/solve.jl")
        end
        """
    @test breach(
        Dict(
            "PostNewtonian.jl" => in_two_pieces,
            "core/more.jl" => "# More.\n",
            "variables/spins.jl" => "# Spins.\n",
        ),
    ) == [
        "core/ is included in pieces, around another part",
        "variables/ is included in pieces, around another part",
    ]

    # A formula outside the parts that hold formulas.
    @test breach(Dict("core/types.jl" => types("@variable q = 1"))) ==
        ["core/types.jl calls `@variable`, but no formula belongs in core/"]

    # The solver named before `evolution/`.
    @test breach(Dict("core/types.jl" => types("import SciMLBase"))) ==
        ["core/types.jl names the solver's package SciMLBase, before evolution/"]

    # A reference module imports its symbols from the package itself.  Such an import is a
    # use of the name, so it does not hide a breach elsewhere, and it is a breach itself
    # where the name belongs to a later part.
    with_references = """
        module PostNewtonian
        include("core/types.jl")
        include("variables/Variables.jl")
        include("references/Paper.jl")
        include("evolution/solve.jl")
        end
        """
    page(line) = "# A paper.\n@formulas module Paper\n$line\nend\n"
    with_page(line, changes=Dict()) = breach(
        merge(
            Dict(
                "PostNewtonian.jl" => with_references,
                "references/Paper.jl" => page(line),
            ),
            changes,
        ),
    )
    @test with_page("import PostNewtonian: M as m") == String[]
    @test with_page(
        "import PostNewtonian: mass", Dict("core/types.jl" => types("f() = mass()"))
    ) == ["core/types.jl uses `mass`, which belongs to variables/, a later part"]
    @test with_page("import PostNewtonian: run") ==
        ["references/Paper.jl uses `run`, which belongs to evolution/, a later part"]
    @test with_page("import ..PostNewtonian.run") ==
        ["references/Paper.jl uses `run`, which belongs to evolution/, a later part"]
end
