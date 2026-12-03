@testitem "A reference module has exact arithmetic and few names" setup = [ToyFormulas] begin
    # A reference module is a bare module with the package's arithmetic in place of
    # Julia's, so that `1 / 3` is a rational and `4π` stays exact until it meets a number
    # of the binary.  This item makes one and reads it: the numbers are exact, the
    # functions of `Base` are absent unless the module asks for them, and the names that a
    # module extends with methods of its own are the package's functions.  `iscompatible`
    # is the exception, because each module defines its own.
    #
    # Code can also reach a module through its `eval` and its `include`, which
    # `@pn_reference` does not see, so the module's own versions of both make the same
    # check for decimals.  Every comparison is exact.
    using PostNewtonian: PostNewtonian, @pn_reference, PNBase

    @pn_reference module Bare
    iscompatible(binary, approximation) = true
    const third = 1 / 3
    const circle = 4π
    const zero = Base.sin(0)
    end

    @test Bare.third === 1//3
    @test !(Bare.circle isa AbstractFloat)
    @test PNBase.inexact(Float64, Bare.circle) === 4 * Float64(π)
    @test PNBase.inexact(BigFloat, Bare.circle) == 4 * big(π)
    @test Bare.zero === 0.0

    @test getglobal(Bare, :/) === PNBase.:/
    @test isdefined(Bare, :ln) && isdefined(Bare, :terms)
    @test !isdefined(Bare, :sin) && !isdefined(Bare, :log) && !isdefined(Bare, :sqrt)
    @test Base.ispublic(@__MODULE__, :Bare)

    @test parentmodule(Bare.iscompatible) === Bare
    for extended ∈ (:c⁻¹exponent, :order_name, :complete_order)
        @test getglobal(Bare, extended) === getglobal(PostNewtonian, extended)
    end
    @test getglobal(Bare, :√) === PNBase.:√

    Bare.eval(:(const quarter = 1 / 4))
    @test Bare.quarter === 1//4
    @test_throws "the decimal literal `0.5`" Bare.eval(:(const half = 0.5))

    directory = mktempdir()
    sound, unsound = joinpath(directory, "sound.jl"), joinpath(directory, "unsound.jl")
    write(sound, "const fifth = 1 / 5\n")
    write(unsound, "const tenth = 0.1\n")
    Bare.include(sound)
    @test Bare.fifth === 1//5
    @test_throws "the decimal literal `0.1`" Bare.include(unsound)
    @test_throws "the decimal literal `0.1`" Bare.include(identity, unsound)
    @test !isdefined(Bare, :tenth)
end

@testitem "Every formula of a reference module checks the module's domain first" setup = [
    ToyFormulas, ToyStates
] begin
    # A reference module defines where its formulas are correct with `iscompatible`, and
    # each of its formulas checks that before anything else, so that a formula is never
    # evaluated silently outside its domain.  The toy paper requires a circular orbit and
    # harmonic coordinates.  This item calls it outside each requirement and reads the
    # error, which has to name the quantity, the module whose `iscompatible` to consult,
    # the type of the binary, and the convention of the approximation.  The eccentric
    # binary is of a state that stores nothing the formula names, so an error other than
    # `IncompatibleBinary` would mean that the check did not come first.
    #
    # A module inside a reference module is a reference module too.  It states a domain of
    # its own or imports its parent's, and a module that does neither is an error when it
    # is made.
    using .ToyFormulas: Paper, at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, IncompatibleBinary, NoSpins, Bound

    binary = orbit()
    @test Paper.ℱ(binary, at(1)) isa Float64

    message = try
        Paper.ℱ(binary, at(1; coordinates=ADM()))
    catch e
        e isa IncompatibleBinary ? sprint(showerror, e) : rethrow()
    end
    @test occursin("ToyFormulas.Paper.ℱ`", message)
    @test occursin("ToyFormulas.Paper.iscompatible`", message)
    @test occursin("Orbit{Float64}", message) && occursin("ADM", message)

    eccentric = Binary(ToyStates.Toy{NoSpins,Bound}(0.25, 1.5))
    @test_throws IncompatibleBinary Paper.ℱ(eccentric, at(1))
    @test_throws IncompatibleBinary Paper.r(eccentric, at(1))

    "A paper for binaries with spins."
    @pn_reference module Narrow
    import ..ToyFormulas.Vocabulary: M
    iscompatible(binary, approximation) = !isnonspinning(binary)
    @variable twice = 2M

    "A part with a wider domain."
    module Wide
        iscompatible(binary, approximation) = true
        const half = 1 / 2
        @variable thrice = 3
    end

    module Same
        import ..Narrow: iscompatible
        @variable once = 1
    end
    end

    # A variable checks the domain as a PN expression does, and without an approximation.
    @test_throws IncompatibleBinary Narrow.twice(binary)
    @test Narrow.Wide.thrice(binary) === 3.0
    @test Narrow.Wide.half === 1//2
    @test Narrow.Wide.iscompatible !== Narrow.iscompatible
    @test Narrow.Same.iscompatible === Narrow.iscompatible
    @test_throws "Narrow.Same.iscompatible` specifies" Narrow.Same.once(binary)
    @test Base.ispublic(Narrow, :Wide) && Base.ispublic(Narrow, :Same)

    # Julia keeps the docstring of a module in the module itself.
    function docstring(mod)
        binding = Base.Docs.Binding(parentmodule(mod), nameof(mod))
        return Base.Docs.meta(mod)[binding].docs[Union{}].text[1]
    end
    @test docstring(Narrow) == "A paper for binaries with spins."
    @test docstring(Narrow.Wide) == "A part with a wider domain."

    # A module that states no domain, at the top or inside another.
    page(text) = Meta.parse("@pn_reference module $text\nend")
    here = @__MODULE__
    @test_throws "`NoDomain` does not define `iscompatible`" Core.eval(
        here, page("NoDomain\nconst a = 1")
    )
    @test_throws "`Inner` does not define `iscompatible`" Core.eval(
        here, page("Outer\niscompatible(binary, approximation) = true\nmodule Inner\nend")
    )
end

@testitem "What does not belong in a reference module is an error" begin
    # `@pn_reference` reads every statement of its module before any of them is evaluated.
    # A decimal literal anywhere in it is an error, in a formula or out of one, unless
    # `@decimals` allows it.  So is a test item, because the test runner does not look
    # inside the module and the item would never run.  So is a `using`, bare or with names,
    # because a definition under a name that it brought in would not give that quantity a
    # formula; `import` is the one way in.  The message for a decimal has to give the place
    # of the decimal, and the item reads the line from it.  Nothing is evaluated here
    # except the last module, whose decimal is inside a module of its own and is found when
    # that module is made.
    using PostNewtonian: PostNewtonian, @pn_reference

    page(text) = Meta.parse("@pn_reference module Page\n$text\nend")
    refused = [
        "const half = 0.5" => "the decimal literal `0.5`",
        "f() = (1, 2.0)" => "the decimal literal `2.0`",
        "iscompatible(binary, approximation) = true\n\nconst late = 1.5" => "none:4",
        "@testitem \"inside\" begin\nend" => "the test item \"inside\" is inside",
        "f() = @testsnippet Inside begin\nend" => "is inside a reference module",
        "using ..Vocabulary" => "`using ..Vocabulary` is inside a reference module",
        "using ..Vocabulary: x" => "is brought in with `import`",
        "begin\nusing LinearAlgebra: dot\nend" => "`using LinearAlgebra: dot` is inside",
    ]
    for (text, message) ∈ refused
        @test_throws message macroexpand(@__MODULE__, page(text))
    end
    @test_throws "applies to a module" macroexpand(@__MODULE__, :(@pn_reference f(x) = 1))
    @test macroexpand(@__MODULE__, page("@decimals const half = 0.5")) isa Expr
    @test macroexpand(@__MODULE__, page("import LinearAlgebra: dot")) isa Expr
    @test macroexpand(@__MODULE__, page("f() = :(using LinearAlgebra)")) isa Expr

    nested = page(
        "iscompatible(binary, approximation) = true\nmodule Inside\nf() = 0.25\nend"
    )
    @test_throws "the decimal literal `0.25`" Core.eval(@__MODULE__, nested)
end

@testitem "A reference module that exists is evaluated into" setup = [ToyFormulas] begin
    # When a file is edited, Revise evaluates the changed text again.  A module made by
    # `@pn_reference` is one statement to it, so the whole module arrives again while the
    # module exists.  The statements are then evaluated in the module that exists, which
    # stays the same object, so that whatever imported a quantity from it still has the
    # quantity.  This item makes a module, makes it again with one formula changed and one
    # added, and checks that the module and the quantity are the same objects and that the
    # values are the new ones.  The comparisons are exact.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference

    @pn_reference module Edited
    iscompatible(binary, approximation) = true
    @pn_expression first = 1
    @pn_expression modes[1] = 1
    end
    binary, pn = orbit(), at(1)
    before = (Edited, Edited.first, Edited.modes, typeof(Edited.first))
    @test Edited.first(binary, pn) === 1.0

    @pn_reference module Edited
    iscompatible(binary, approximation) = true
    @pn_expression first = 2
    @pn_expression modes[1] = 3
    @pn_expression second = 1 + first
    const third = 1 / 3
    end
    @test (Edited, Edited.first, Edited.modes, typeof(Edited.first)) === before
    @test Edited.first(binary, pn) === 2.0
    @test Edited.modes[1](binary, pn) === 3.0
    @test Edited.second(binary, pn) === 3.0
    @test Edited.third === 1//3
end

@testitem "The forms that the pages use give what their papers mean" setup = [ToyFormulas] begin
    # The pages of stage 2 were written before the macros existed, and they use forms that
    # the toy modules of the other items do not.  This item copies those forms onto the toy
    # vocabulary: the direction of a spin that may vanish, from Alvi (2001); the general
    # member of the modes of Blanchet (2013), which chooses a branch by the indices and has
    # an index in an exponent; a variable that states its power and has a label, as Eq. (19)
    # of Alvi (2001) does, here the `x` of Eq. (375) of Blanchet (2024), whose power of 2/3
    # is of a product, as on the page of Vines et al. (2011); and a quantity on the binary
    # with its bodies exchanged, outside an expansion as on the page of Racine (2008) and
    # inside one as on the page of Alvi (2001).  Each value is compared with the printed
    # formula evaluated by hand, exactly where the numbers are whole and to a few rounding
    # errors otherwise.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, expansion, NoTerm, swapped
    using PostNewtonian: PNExpansionVariable
    using StaticArrays: SVector

    # The formatter is turned off, as it is for the pages, so that each form stays as typed.
    #! format: off
    @pn_reference module Copied
    import ..ToyFormulas.Vocabulary: c, G, M, M₁, M₂, ν, v, x
    import PostNewtonian: swapped
    import StaticArrays: SVector
    iscompatible(binary, approximation) = true

    @variable L̂ = SVector(0, 0, 1)
    @variable χ₁ = M₁ - 3/5
    @variable χ₂ = M₂
    @variable χ⃗₁ = χ₁ * SVector(1, 0, 0)
    @variable χ⃗₂ = χ₂ * SVector(1, 0, 0)
    @variable Ŝ₁ = χ₁ == 0 ? L̂ : χ⃗₁/χ₁
    @variable Ŝ₂ = χ₂ == 0 ? L̂ : χ⃗₂/χ₂

    @variable σ[ℓ] = 1 - ℓ * ν
    @pn_expression ℋ[2, 2] = @pn_expansion(1 + x)
    @pn_expression ℋ[ℓ, m] =
        if m < 0
            @pn_expansion((-1)^ℓ * conj(ℋ[ℓ, -m]))
        elseif m == 0
            0
        elseif iseven(ℓ + m)
            (-1)^((ℓ - m + 2) ÷ 2) / (
                2^(ℓ + 1) * factorial((ℓ + m) ÷ 2) * factorial((ℓ - m) ÷ 2) *
                doublefactorial(2ℓ - 1)
            ) *
            (
                5(ℓ + 1) * (ℓ + 2) * factorial(ℓ + m) * factorial(ℓ - m) /
                (ℓ * (ℓ - 1) * (2ℓ + 1))
            )^(1/2) *
            @pn_expansion(σ[ℓ] * (im * m)^ℓ * x^(ℓ/2 - 1))
        else
            0
        end

    @variable eq="375" x₃₇₅::PNExpansionVariable{2} = (G * M * v^3 / c^3)^(2/3)

    @pn_expression first_body = M₁ * @pn_expansion(1 + x)
    @pn_expression second_body = first_body(swapped(binary))
    @pn_expression second_series = @pn_expansion(first_body(swapped(binary)))
    end
    #! format: on

    binary, pn = orbit(), at(2)
    ν, v = 0.6 * 0.4, 0.23
    x = v^2
    close(a, b) = isapprox(a, b; rtol=8eps())

    # The first spin vanishes, so its direction is that of the orbit.
    @test Copied.χ₁(binary) === 0.0
    @test Copied.Ŝ₁(binary) == SVector(0, 0, 1)
    @test Copied.Ŝ₂(binary) === SVector(1.0, 0.0, 0.0)

    # The first of Eqs. (330) for `ℓ = 4, m = 2` and for `ℓ = 5, m = 3`, with the numbers
    # worked out: the factorials give 1/20160 and √2000, and 1/1451520 and √(16934400/220).
    H42 = sqrt(2000) / 20160 * (1 - 4ν) * 16 * x
    H53 = sqrt(16934400 / 220) / 1451520 * (1 - 5ν) * 243im * v^3
    @test close(Copied.ℋ[4, 2](binary, pn), H42)
    @test close(Copied.ℋ[5, 3](binary, pn), H53)
    @test expansion(Copied.ℋ[4, 2], binary, pn).coefficients[1:2] === (NoTerm(), NoTerm())
    @test expansion(Copied.ℋ[5, 3], binary, pn).coefficients[1:3] ===
        (NoTerm(), NoTerm(), NoTerm())
    @test close(Copied.ℋ[4, -2](binary, pn), H42)
    @test close(Copied.ℋ[5, -3](binary, pn), -conj(H53))
    @test Copied.ℋ[4, 0](binary, pn) === 0.0
    @test Copied.ℋ[4, 1](binary, pn) === 0.0
    @test Copied.ℋ[2, 2](binary, pn) === 1 + x
    @inferred Copied.ℋ[5, -3](binary, pn)

    @test Copied.x₃₇₅ isa PNExpansionVariable{2}
    @test Copied.Eq_375 === Copied.x₃₇₅
    @test close(Copied.x₃₇₅(binary), x)

    # On the exchanged binary the first body has the mass 0.4.  Outside an expansion the
    # quantity is its value, and inside one it is its series.
    @test close(Copied.second_body(binary, pn), 0.4 * (1 + x))
    @test length(expansion(Copied.second_body, binary, pn).coefficients) == 1
    @test expansion(Copied.second_series, binary, pn).coefficients === (0.4, NoTerm(), 0.4x)
end

@testitem "Every definition on the pages is one that the macros can read" begin
    # The pages of stage 2 cannot load until the vocabulary is written, so this item reads
    # them without evaluating anything.  Each page is expanded one level by
    # `@pn_reference`, which checks its statements for decimals and for test items, and
    # each `@variable` and `@pn_expression` on it is parsed as the macros parse a
    # definition, which checks its target and its label.  A failure lists the page, the
    # line, and the message, and the last test shows that a mistaken target is found.  The
    # formulas themselves are not read, because that needs the quantities that they name;
    # loading the pages will do that, and will take the place of this item.
    using PostNewtonian: PostNewtonian, @pn_reference, Definition, ismacro

    # Every `@variable` and `@pn_expression` inside an expression.
    definitions!(found, x) = found
    function definitions!(found, ex::Expr)
        macros = (Symbol("@variable"), Symbol("@pn_expression"))
        any(name -> ismacro(ex, name), macros) && push!(found, ex)
        foreach(argument -> definitions!(found, argument), ex.args)
        return found
    end

    # What went wrong when `f` was called, or `nothing`.
    function problem(f)
        try
            f()
            return nothing
        catch e
            return sprint(showerror, e)
        end
    end

    pages = readdir(joinpath(pkgdir(PostNewtonian), "src", "references"); join=true)
    problems = String[]
    for page ∈ pages
        found = Expr[]
        for statement ∈ Meta.parseall(read(page, String); filename=page).args
            ismacro(statement, Symbol("@pn_reference")) || continue
            message = problem(() -> macroexpand(@__MODULE__, statement; recursive=false))
            message === nothing || push!(problems, "$(basename(page)): $message")
            definitions!(found, statement)
        end
        isempty(found) && push!(problems, "$(basename(page)): no definition was found")
        for definition ∈ found
            line = definition.args[2].line
            message = problem(() -> Definition(definition.args[3:end]))
            message === nothing || push!(problems, "$(basename(page)):$line: $message")
        end
    end
    @test length(pages) ≥ 26
    @test problems == String[]

    # The same reading finds a mistake where there is one.
    @test occursin("an index of `t`", problem(() -> Definition((:(t[k + 1] = 1),))))
end

@testmodule Homogeneity begin
    # The test of homogeneity of section 3.4 of the plan.  In a correct series that is typed
    # in `v` or `x`, the coefficient of the power `k` of `1/c` scales with the speed as
    # `v^(p + k)`, where `p` is one number for the whole series.  A power that was counted
    # twice, not counted, or placed wrongly breaks that scaling where it occurs.  The test
    # needs no reference value, and it does not see a wrong coefficient.  Where the caller
    # knows the power of `v` in front of the series, `p` has to be that number as well.
    using PostNewtonian: NoTerm

    # The number `p` of the series that `series_at(v)` gives at the speed `v`, or `nothing`
    # where the coefficients do not scale with one `p`.  Each coefficient is compared at `v`
    # and at `λ v`, and a series with a logarithm in it needs a looser tolerance.
    function scaling(series_at, v; λ=1.1, tolerance=1e-9)
        a, b = series_at(v).coefficients, series_at(λ * v).coefficients
        length(a) == length(b) || return nothing
        present = [k for k ∈ eachindex(a) if !(a[k] isa NoTerm)]
        exponents = [log(abs(b[k] / a[k])) / log(λ) - (k - 1) for k ∈ present]
        p = first(exponents)
        return all(q -> abs(q - p) ≤ tolerance, exponents) ? p : nothing
    end
end

@testitem "A series whose powers are counted wrongly is not homogeneous" setup = [
    ToyFormulas, Homogeneity
] begin
    # Section 3.4 of the plan names three mistakes that stay silent when a formula runs:
    # dividing the vocabulary's `v` by `c`, which counts each power twice; a small quantity
    # without a declared power, whose powers are then not counted; and a contribution with a
    # factor of its own that is not placed at its power.  This item writes each mistake
    # beside its correct form, and shows that the test of homogeneity passes the correct
    # series and fails the mistaken one.  The correct series scale with `v^(p + k)` to
    # within 1e-9 in the exponent, and each mistake changes an exponent by more than 1e-6.
    # The test will be applied to every series of the pages when they load.
    using .ToyFormulas: Orbit, Paper, at
    using .Homogeneity: scaling
    using PostNewtonian: PostNewtonian, @pn_reference, expansion

    @pn_reference module Mistakes
    import ..ToyFormulas.Vocabulary: c, v, x
    iscompatible(binary, approximation) = true
    @pn_expression right = x^5 * @pn_expansion(1 + v^2 + v^3)
    @pn_expression twice_counted = x^5 * @pn_expansion(1 + (v / c)^2 + (v / c)^3)

    @variable small = v^2
    @pn_expression uncounted = @pn_expansion(1 + small + x^2)

    @pn_expression tidal = x^5 * @pn_expansion(1 + 2x)
    @pn_expression placed = @pn_expansion(1 + x + tidal / c^10)
    @pn_expression unplaced = @pn_expansion(1 + x + tidal)
    end

    pn = at(6; replacements=(Paper.a₆ => -239,))
    series(q) = v -> expansion(q, Binary(Orbit(0.6, 0.4, v)), pn)
    close(p, expected) = p !== nothing && abs(p - expected) < 1e-9

    # The toy paper's flux has `v¹⁰` in front, its energy `v²`, and its separation `v⁻²`.
    @test close(scaling(series(Paper.ℱ), 0.23), 10)
    @test close(scaling(series(Paper.E), 0.23), 2)
    @test close(scaling(series(Paper.r), 0.23), -2)

    @test close(scaling(series(Mistakes.right), 0.23), 10)
    @test scaling(series(Mistakes.twice_counted), 0.23) === nothing

    @test scaling(series(Mistakes.uncounted), 0.23) === nothing

    @test close(scaling(series(Mistakes.placed), 0.23), 0)
    @test scaling(series(Mistakes.unplaced), 0.23) === nothing
end
