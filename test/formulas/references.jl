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
