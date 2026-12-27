# Every error message of the package has one form, which is checked here by reading the
# source.

@testitem "Every error message has the form of the others" begin
    # A message begins on the line after the type of its error, is written as sentences in
    # lines of at most 60 characters, and ends by naming the docstring to read.  A value
    # whose width varies, such as what was written in place of what was expected, stands
    # on a line of its own, as in "Got `t[k + 1]`." or "Binary: `…`", and is not counted.
    # Every message in `src` outside `src/references` is read from the source, without
    # being raised: the text of each `ArgumentError` and `DomainError`, each string
    # assigned to `message`, which is raised in generated code, and the text that a
    # `showerror` method of the package prints.  An interpolated value elsewhere is
    # counted as one character, so a line that is reported as too long is too long for
    # every value.  A failure names the file and the line of the message and what is
    # wrong with it, down to a single character too many.
    using PostNewtonian: PostNewtonian

    # The text of a message as it is written: a literal as it is, and anything
    # interpolated as one character.
    text(s::AbstractString) = s
    text(_) = "·"
    function text(ex::Expr)
        if ex.head === :string
            return join(a isa AbstractString ? a : "·" for a ∈ ex.args)
        elseif Meta.isexpr(ex, :call) && ex.args[1] === :*
            return join(text(a) for a ∈ ex.args[2:end])
        end
        return "·"
    end
    function isstring(x)
        (x isa AbstractString || Meta.isexpr(x, :string)) && return true
        return Meta.isexpr(x, :call) && x.args[1] === :* && all(isstring, x.args[2:end])
    end

    # Each message, as `(place, kind, text)`.  `kind` is `:exception` for the text of a
    # `showerror` method, `:domain` for that of a `DomainError`, which prints its value on
    # the line of its type, and `:argument` for the rest.  `line` is the line last passed.
    function messages!(found, ex, file, line, showing)
        ex isa Expr || return found
        f = Meta.isexpr(ex, :call) ? ex.args[1] : nothing
        place = "$file:$(line[])"
        if f ∈ (:ArgumentError, :(Base.ArgumentError)) && isstring(ex.args[end])
            push!(found, (place, :argument, text(ex.args[end])))
        elseif f ∈ (:DomainError, :(Base.DomainError)) && isstring(ex.args[end])
            push!(found, (place, :domain, text(ex.args[end])))
        elseif Meta.isexpr(ex, :(=)) && ex.args[1] === :message && isstring(ex.args[2])
            push!(found, (place, :argument, text(ex.args[2])))
        elseif showing && f === :print
            push!(found, (place, :exception, join(text(a) for a ∈ ex.args[3:end])))
        end
        if Meta.isexpr(ex, :function) && Meta.isexpr(ex.args[1], :call)
            showing = ex.args[1].args[1] == :(Base.showerror)
        end
        for a ∈ ex.args
            a isa LineNumberNode && (line[] = a.line)
            messages!(found, a, file, line, showing)
        end
        return found
    end

    isvalue(line) = startswith(line, "Got ") || occursin(r"^[A-Z][a-z]+: `", line)
    function complaints(kind, message)
        lines = split(message, '\n')
        found = String[]
        if kind === :argument
            first(lines) == "" || push!(found, "it does not begin with a newline")
        elseif kind === :exception
            occursin(r"^[A-Za-z]+:$", first(lines)) || push!(found, "no line `Type:` first")
        end
        for line ∈ lines
            isodd(count(==('`'), line)) && push!(found, "a code span is broken: $line")
            isvalue(line) ||
                length(line) ≤ 60 ||
                push!(found, "a line of $(length(line)) characters: $line")
        end
        endswith(message, ".") || push!(found, "it does not end with a period")
        occursin(r"See the docstrings? of `", message) ||
            push!(found, "it does not name a docstring")
        return found
    end

    root = pkgdir(PostNewtonian)
    found = []
    for (directory, _, files) ∈ walkdir(joinpath(root, "src"))
        startswith(relpath(directory, joinpath(root, "src")), "references") && continue
        for name ∈ filter(endswith(".jl"), files)
            path = joinpath(directory, name)
            source = Meta.parseall(read(path, String); filename=path)
            messages!(found, source, relpath(path, root), Ref(0), false)
        end
    end
    problems = String[]
    for (place, kind, message) ∈ found, complaint ∈ complaints(kind, message)
        push!(problems, "$place: $complaint")
    end
    @test length(found) ≥ 56
    @test problems == String[]

    # The same reading finds each kind of mistake where there is one.
    see = "\nSee the docstring of `x`."
    @test complaints(:argument, "No newline." * see) == ["it does not begin with a newline"]
    @test complaints(:argument, "\n" * "x"^60 * "." * see) ==
        ["a line of 61 characters: $("x"^60)."]
    @test complaints(:argument, "\nGot `" * "x"^70 * "`." * see) == String[]
    @test complaints(:argument, "\nA `broken\nspan`." * see) ==
        ["a code span is broken: A `broken", "a code span is broken: span`."]
    @test complaints(:exception, "Missing: text." * see) == ["no line `Type:` first"]
    @test complaints(:domain, "No docstring is named.") == ["it does not name a docstring"]
    @test complaints(:domain, "See the docstring of `x`") ==
        ["it does not end with a period"]
end
