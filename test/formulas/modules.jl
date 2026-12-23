@testitem "A formula module has exact arithmetic and few names" setup = [ToyFormulas] begin
    # A formula module is a bare module with the package's arithmetic in place of
    # Julia's, so that `1 / 3` is a rational and `4π` stays exact until it meets a number
    # of the binary.  This item makes one and reads it: the numbers are exact, the
    # functions of `Base` are absent unless the module asks for them, and the names that a
    # module extends with methods of its own are the package's functions.  `iscompatible`
    # is the exception, because each module defines its own.
    #
    # Code can also reach a module through its `eval` and its `include`, which
    # `@formulas` does not see, so the module's own versions of both make the same
    # check for decimals.  Every comparison is exact.
    using PostNewtonian: PostNewtonian, @formulas, PNBase

    @formulas module Bare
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
    for extended ∈ (:c⁻¹exponent, :order_name, :complete_order, :dimension)
        @test getglobal(Bare, extended) === getglobal(PostNewtonian, extended)
    end

    Bare.eval(:(const quarter = 1 / 4))
    @test Bare.quarter === 1//4
    @test_throws "Got `0.5`" Bare.eval(:(const half = 0.5))

    directory = mktempdir()
    sound, unsound = joinpath(directory, "sound.jl"), joinpath(directory, "unsound.jl")
    write(sound, "const fifth = 1 / 5\n")
    write(unsound, "const tenth = 0.1\n")
    Bare.include(sound)
    @test Bare.fifth === 1//5
    @test_throws "Got `0.1`" Bare.include(unsound)
    @test_throws "Got `0.1`" Bare.include(identity, unsound)
    @test !isdefined(Bare, :tenth)
end

@testitem "Every formula checks the domain of its formula module first" setup = [
    ToyFormulas, ToyStates
] begin
    # A formula module defines where its formulas are correct with `iscompatible`, and
    # each of its formulas checks that before anything else, so that a formula is never
    # evaluated silently outside its domain.  The toy paper requires a circular orbit and
    # harmonic coordinates.  This item calls it outside each requirement and reads the
    # error, which has to name the quantity, the module whose `iscompatible` to consult,
    # the type of the binary, and the convention of the approximation.  The eccentric
    # binary is of a state that stores nothing the formula names, so an error other than
    # `IncompatibleBinary` would mean that the check did not come first.
    #
    # A module inside a formula module is a formula module too.  It states a domain of
    # its own or imports its parent's, and a module that does neither is an error when it
    # is made.
    using .ToyFormulas: Paper, at, orbit
    using PostNewtonian: PostNewtonian, @formulas, IncompatibleBinary, NoSpins, Bound, ADM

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
    @formulas module Narrow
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
    @test_throws "Narrow.Same.iscompatible`\n" Narrow.Same.once(binary)
    @test Base.ispublic(Narrow, :Wide) && Base.ispublic(Narrow, :Same)

    # Julia keeps the docstring of a module in the module itself.
    function docstring(mod)
        binding = Base.Docs.Binding(parentmodule(mod), nameof(mod))
        return Base.Docs.meta(mod)[binding].docs[Union{}].text[1]
    end
    @test docstring(Narrow) == "A paper for binaries with spins."
    @test docstring(Narrow.Wide) == "A part with a wider domain."

    # A module that states no domain, at the top or inside another.
    page(text) = Meta.parse("@formulas module $text\nend")
    here = @__MODULE__
    @test_throws "The formula module `NoDomain` does not define" Core.eval(
        here, page("NoDomain\nconst a = 1")
    )
    @test_throws "The formula module `Inner` does not define" Core.eval(
        here, page("Outer\niscompatible(binary, approximation) = true\nmodule Inner\nend")
    )
end

@testitem "Anything that does not belong in a formula module is an error" begin
    # `@formulas` reads every statement of its module before any of them is evaluated.
    # A decimal literal anywhere in it is an error, in a formula or out of one, unless
    # `@decimals` allows it.  So is a test item, because the test runner does not look
    # inside the module and the item would never run.  So is a `using`, bare or with names,
    # because a definition under a name that it brought in would not give that quantity a
    # formula; `import` is the one way in.  The message for a decimal has to give the place
    # of the decimal, and the item reads the line from it.  Nothing is evaluated here
    # except the last module, whose decimal is inside a module of its own and is found when
    # that module is made.
    using PostNewtonian: PostNewtonian, @formulas

    page(text) = Meta.parse("@formulas module Page\n$text\nend")
    refused = [
        "const half = 0.5" => "Got `0.5`",
        "f() = (1, 2.0)" => "Got `2.0`",
        "iscompatible(binary, approximation) = true\n\nconst late = 1.5" => "none:4",
        "@testitem \"inside\" begin\nend" => "The test item \"inside\" is inside",
        "f() = @testsnippet Inside begin\nend" => "is inside a formula module",
        "using ..Vocabulary" => "Got `using ..Vocabulary`.",
        "using ..Vocabulary: x" => "Got `using ..Vocabulary: x`.",
        "begin\nusing LinearAlgebra: dot\nend" => "Got `using LinearAlgebra: dot`.",
    ]
    for (text, message) ∈ refused
        @test_throws message macroexpand(@__MODULE__, page(text))
    end
    @test_throws "should be applied to a module" macroexpand(
        @__MODULE__, :(@formulas f(x) = 1)
    )
    @test macroexpand(@__MODULE__, page("@decimals const half = 0.5")) isa Expr
    @test macroexpand(@__MODULE__, page("import LinearAlgebra: dot")) isa Expr
    @test macroexpand(@__MODULE__, page("f() = :(using LinearAlgebra)")) isa Expr

    nested = page(
        "iscompatible(binary, approximation) = true\nmodule Inside\nf() = 0.25\nend"
    )
    @test_throws "Got `0.25`" Core.eval(@__MODULE__, nested)
end

@testitem "A formula module that exists is evaluated into" setup = [ToyFormulas] begin
    # When a file is edited, Revise evaluates the changed text again.  A module made by
    # `@formulas` is one statement to it, so the whole module arrives again while the
    # module exists.  The statements are then evaluated in the module that exists, which
    # stays the same object, so that whatever imported a quantity from it still has the
    # quantity.  This item makes a module, makes it again with one formula changed and one
    # added, and checks that the module and the quantity are the same objects and that the
    # values are the new ones.  The comparisons are exact.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, @formulas

    @formulas module Edited
    iscompatible(binary, approximation) = true
    @pn_expression first = 1
    @pn_expression modes[1] = 1
    end
    binary, pn = orbit(), at(1)
    before = (Edited, Edited.first, Edited.modes, typeof(Edited.first))
    @test Edited.first(binary, pn) === 1.0

    @formulas module Edited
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

@testitem "Definitions copied from `src/references` match their printed formulas" setup = [
    ToyFormulas
] begin
    # Each paper has a reference module in `src/references`.  Those modules were written
    # before the macros existed, and some of their definitions are written in ways that the
    # toy modules of the other items do not use.  This item copies each such definition
    # onto the toy vocabulary: the direction of a spin that may vanish, from Alvi (2001);
    # the general member of the modes of Blanchet (2013), which chooses a branch by the
    # indices and has an index in an exponent; a variable that states its power and has a
    # label, as Eq. (19) of Alvi (2001) does, here the `x` of Eq. (375) of Blanchet (2024),
    # whose power of 2/3 is of a product, as in the module of Vines et al. (2011); and a
    # quantity on the binary with its bodies exchanged, outside an expansion as in the
    # module of Racine (2008) and inside one as in the module of Alvi (2001).  Each value is
    # compared with the printed formula evaluated by hand, exactly where the numbers are
    # whole and to a few rounding errors otherwise.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, @formulas, expansion, NoTerm, swapped
    using PostNewtonian: PNExpansionVariable
    using StaticArrays: SVector

    # The formatter is turned off, as it is in `src/references`, so that each definition
    # stays as typed.
    #! format: off
    @formulas module Copied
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
    ϵ = 8eps()

    # The first spin vanishes, so its direction is that of the orbit.
    @test Copied.χ₁(binary) === 0.0
    @test Copied.Ŝ₁(binary) == SVector(0, 0, 1)
    @test Copied.Ŝ₂(binary) === SVector(1.0, 0.0, 0.0)

    # The first of Eqs. (330) for `ℓ = 4, m = 2` and for `ℓ = 5, m = 3`, with the numbers
    # worked out: the factorials give 1/20160 and √2000, and 1/1451520 and √(16934400/220).
    H42 = sqrt(2000) / 20160 * (1 - 4ν) * 16 * x
    H53 = sqrt(16934400 / 220) / 1451520 * (1 - 5ν) * 243im * v^3
    @test Copied.ℋ[4, 2](binary, pn) ≈ H42 rtol = ϵ
    @test Copied.ℋ[5, 3](binary, pn) ≈ H53 rtol = ϵ
    @test expansion(Copied.ℋ[4, 2], binary, pn).coefficients[1:2] === (NoTerm(), NoTerm())
    @test expansion(Copied.ℋ[5, 3], binary, pn).coefficients[1:3] ===
        (NoTerm(), NoTerm(), NoTerm())
    @test Copied.ℋ[4, -2](binary, pn) ≈ H42 rtol = ϵ
    @test Copied.ℋ[5, -3](binary, pn) ≈ -conj(H53) rtol = ϵ
    @test Copied.ℋ[4, 0](binary, pn) === 0.0
    @test Copied.ℋ[4, 1](binary, pn) === 0.0
    @test Copied.ℋ[2, 2](binary, pn) === 1 + x
    @inferred Copied.ℋ[5, -3](binary, pn)

    @test Copied.x₃₇₅ isa PNExpansionVariable{2}
    @test Copied.Eq_375 === Copied.x₃₇₅
    @test Copied.x₃₇₅(binary) ≈ x rtol = ϵ

    # On the exchanged binary the first body has the mass 0.4.  Outside an expansion the
    # quantity is its value, and inside one it is its series.
    @test Copied.second_body(binary, pn) ≈ 0.4 * (1 + x) rtol = ϵ
    @test length(expansion(Copied.second_body, binary, pn).coefficients) == 1
    @test expansion(Copied.second_series, binary, pn).coefficients === (0.4, NoTerm(), 0.4x)
end

@testitem "Two papers may use one name for different quantities" setup = [ToyFormulas] begin
    # A quantity is identified by its module together with its name, so two papers may use
    # one name for different quantities, and two names for one quantity.  The first paper
    # here writes `η` for the mass ratio that the toy vocabulary calls `ν`, as the modules
    # of Favata (2008) and Kidder (1995) in `src/references` do, and it defines a `ν` of
    # its own.  The second paper does the reverse.  A third module uses quantities of both,
    # renamed in its imports or written with a dot.  Each expected value is the same
    # arithmetic done by hand in the same order, so the comparisons are exact.  A formula
    # that read the other paper's quantity of the same name would differ from its expected
    # value in the third digit.
    using .ToyFormulas: Vocabulary, at, orbit
    using PostNewtonian: PostNewtonian, @formulas

    # The formatter is turned off, as it is in `src/references`, so that each definition
    # stays as typed.
    #! format: off
    @formulas module First
    import ..ToyFormulas.Vocabulary: ν as η, x
    iscompatible(binary, approximation) = true
    @variable ν = 3x
    @pn_expression E = η * @pn_expansion(1 + ν * x)
    end

    @formulas module Second
    import ..ToyFormulas.Vocabulary: ν, x
    iscompatible(binary, approximation) = true
    @variable η = 7x^2
    @pn_expression ℱ = ν * @pn_expansion(1 + η * x)
    end

    @formulas module Both
    import ..First, ..Second
    import ..First: E, ν as ν₁
    import ..Second: ℱ, η as η₂
    import ..ToyFormulas.Vocabulary: ν, x
    iscompatible(binary, approximation) = true
    @pn_expression ratio = ℱ / E
    @pn_expression renamed = ν * @pn_expansion(1 + ν₁ * x + η₂ * x^2)
    @pn_expression dotted = ν * @pn_expansion(1 + First.ν * x + Second.η * x^2)
    end
    #! format: on

    binary, pn = orbit(), at(3)
    x = 0.23^2
    mass_ratio = 0.6 * 0.4 / (0.6 + 0.4)^2

    # One quantity under two names, and two quantities under one name.
    @test First.η === Second.ν === Vocabulary.ν
    @test First.ν !== Vocabulary.ν
    @test Second.η !== First.η
    @test Both.ν₁ === First.ν
    @test Both.η₂ === Second.η

    # Each paper's formula has that paper's meanings.
    @test First.η(binary) === Second.ν(binary) === mass_ratio
    @test First.ν(binary) === 3x
    @test Second.η(binary) === 7x^2
    E = mass_ratio * (1 + 3x * x)
    ℱ = mass_ratio * (1 + 7x^2 * x)
    @test First.E(binary, pn) === E
    @test Second.ℱ(binary, pn) === ℱ

    # The two papers together: outside any module, and in the third module.
    @test Second.ℱ(binary, pn) / First.E(binary, pn) === ℱ / E
    @test Both.ratio(binary, pn) === ℱ / E
    @test Both.renamed(binary, pn) === mass_ratio * (1 + 3x * x + 7x^2 * x^2)
    @test Both.dotted(binary, pn) === Both.renamed(binary, pn)
end

@testitem "Every formula module in `src/references` has its contract checked" begin
    # Each file in `src/references` defines the formula module of one paper, with the same
    # name as the file, and may define submodules inside it.  Below the module, a test item
    # calls `check_reference` on each of them, because a call checks only the formulas of
    # the module that it is given.  This item parses every file without evaluating it,
    # collects the formula modules that the file defines, submodules included, and the
    # modules that are the first arguments of its calls of `check_reference`, and requires
    # the two lists to be equal, so a single module without a call, or a call of a module
    # that the file doesn't define, is found.  Every call must also give samples outside the
    # domain, since a domain that admits too much is found only by them.  The last tests
    # show that a submodule without a call, and a call without samples outside, are found.
    using PostNewtonian: PostNewtonian, ismacro

    # The formula modules that an expression defines, each with the names of its parents
    # first.
    defined!(found, x, parent) = found
    function defined!(found, ex::Expr, parent)
        if ex.head === :module
            name = join(filter(!isempty, [parent, string(ex.args[2])]), ".")
            push!(found, name)
            defined!(found, ex.args[3], name)
        else
            foreach(argument -> defined!(found, argument, parent), ex.args)
        end
        return found
    end

    # The modules that are the first arguments of the calls of `check_reference` in an
    # expression.
    checked!(found, x) = found
    function checked!(found, ex::Expr)
        if ex.head === :call && ex.args[1] === :check_reference
            arguments = filter(a -> !(a isa Expr && a.head ∈ (:parameters, :kw)), ex.args)
            push!(found, string(arguments[2]))
        end
        foreach(argument -> checked!(found, argument), ex.args)
        return found
    end

    # The names of the keywords of each call of `check_reference` in an expression.
    keywords!(found, x) = found
    function keywords!(found, ex::Expr)
        if ex.head === :call && ex.args[1] === :check_reference
            given = []
            for a ∈ ex.args
                a isa Expr && a.head === :kw && push!(given, a)
                a isa Expr && a.head === :parameters && append!(given, a.args)
            end
            push!(found, [k isa Symbol ? k : first(k.args) for k ∈ given])
        end
        foreach(argument -> keywords!(found, argument), ex.args)
        return found
    end

    # The two lists of a file, sorted and without repeats.
    function modules(source)
        statements = Meta.parseall(source).args
        formulas = filter(s -> ismacro(s, Symbol("@formulas")), statements)
        defined = sort(unique(defined!(String[], Expr(:block, formulas...), "")))
        checked = sort(unique(checked!(String[], Expr(:block, statements...))))
        return defined, checked
    end

    files = readdir(joinpath(pkgdir(PostNewtonian), "src", "references"); join=true)
    @test length(files) ≥ 27
    for file ∈ files
        defined, checked = modules(read(file, String))
        @test first(defined) == first(splitext(basename(file)))
        @test defined == checked
        @test all(k -> :outside ∈ k, keywords!([], Meta.parseall(read(file, String))))
    end

    # A submodule without a call of its own is found.
    source = """
        @formulas module Paper
        module Section
        end
        end
        @testitem "Paper" begin
            check_reference(Paper, binary => approximation; outside=())
        end
        """
    @test modules(source) == (["Paper", "Paper.Section"], ["Paper"])

    # A call without samples outside is found.
    @test keywords!([], Meta.parseall(source)) == [[:outside]]
    @test keywords!([], Meta.parse("check_reference(Paper, sample; ℓₘₐₓ=3)")) == [[:ℓₘₐₓ]]
end

@testmodule Homogeneity begin
    # The test of homogeneity of section 3.4 of the plan.  In a correct series that is typed
    # in `v` or `x`, the coefficient of the power `k` of `1/c` scales with the speed as
    # `v^(p + k)`, where `p` is one number for the whole series, apart from logarithms of
    # the speed.  A power that was counted twice, not counted, or placed wrongly breaks
    # that scaling where it occurs.  The test does not need a reference value, and it does
    # not see a wrong coefficient.  Where the caller knows the power of `v` in front of the
    # series, `p` has to be that number as well.
    using PostNewtonian: NoTerm
    using Quaternionic: AbstractQuaternion, components

    # A number at the speed `λ v`, beside the same number at the speed `v`.  Arithmetic acts
    # on both, and a logarithm is that of the second, so the logarithms of a formula keep
    # their values while everything else scales.
    struct Rescaled{T<:Real} <: Real
        scaled::T
        plain::T
    end
    Rescaled{T}(x::Rescaled{T}) where {T} = x
    Rescaled{T}(x::Real) where {T} = Rescaled{T}(T(x), T(x))

    Base.promote_rule(::Type{Rescaled{T}}, ::Type{<:Real}) where {T} = Rescaled{T}
    Base.zero(::Type{Rescaled{T}}) where {T} = Rescaled{T}(zero(T))
    Base.one(::Type{Rescaled{T}}) where {T} = Rescaled{T}(one(T))

    for f ∈ (:+, :-, :*, :/, :^)
        @eval function Base.$f(a::Rescaled{T}, b::Rescaled{T}) where {T}
            return Rescaled($f(a.scaled, b.scaled), $f(a.plain, b.plain))
        end
    end
    for f ∈ (:-, :inv, :sqrt, :cbrt, :float, :exp, :sin, :cos)
        @eval Base.$f(a::Rescaled) = Rescaled($f(a.scaled), $f(a.plain))
    end
    Base.:^(a::Rescaled, n::Integer) = Rescaled(a.scaled^n, a.plain^n)
    Base.log(a::Rescaled) = Rescaled(log(a.plain), log(a.plain))
    Base.isfinite(a::Rescaled) = isfinite(a.scaled) && isfinite(a.plain)

    # A comparison, which chooses a branch such as that of a frame, is of the values at
    # `v`, as a logarithm is.
    Base.:<(a::Rescaled{T}, b::Rescaled{T}) where {T} = a.plain < b.plain

    # The sizes of a coefficient at the speeds `λ v` and `v`, for a real, complex, or vector
    # coefficient.
    sizes(c::Rescaled) = (abs(c.scaled), abs(c.plain))
    sizes(c::Complex) = hypot.(sizes(real(c)), sizes(imag(c)))
    sizes(c::AbstractQuaternion) = hypot.(map(sizes, Tuple(components(c)))...)

    # The number `p` of the series that `series_at(v)` gives at the speed `v`, or `nothing`
    # where the coefficients do not scale with one `p`.  The series is evaluated once, at
    # the speed `λ v` with its logarithms taken at `v`, and a coefficient that is zero is
    # left out.
    function scaling(series_at, v; λ=1.1, tolerance=1e-9)
        coefficients = series_at(Rescaled(λ * v, v)).coefficients
        present = [(k, sizes(c)) for (k, c) ∈ pairs(coefficients) if !(c isa NoTerm)]
        exponents = [
            log(scaled / plain) / log(λ) - (k - 1) for
            (k, (scaled, plain)) ∈ present if !iszero(plain)
        ]
        p = first(exponents)
        return all(q -> abs(q - p) ≤ tolerance, exponents) ? p : nothing
    end
end

@testitem "A series whose powers are counted incorrectly is not homogeneous" setup = [
    ToyFormulas, Homogeneity
] begin
    # Section 3.4 of the plan names three mistakes that stay silent when a formula runs:
    # dividing the vocabulary's `v` by `c`, which counts each power twice; a small quantity
    # without a declared power, whose powers are then not counted; and a contribution with a
    # factor of its own that is not placed at its power.  This item writes each mistake
    # beside its correct form, and shows that the test of homogeneity passes the correct
    # series and fails the mistaken one.  The correct series scale with `v^(p + k)` to
    # within 1e-9 in the exponent, and each mistake changes an exponent by more than 1e-6.
    # A logarithm of the speed does not scale as a power: with plain numbers at two speeds,
    # the exponent of a coefficient shaped like that of the 3PN flux is off by a tenth.  So
    # the test evaluates a series on a number whose logarithm does not change with the
    # speed, and this item checks that number, two correct series with a logarithm, and one
    # mistaken one.
    # The item "The series of the reference modules and the package's expressions are
    # homogeneous", in `test/references`, applies the test to every series in
    # `src/references` and `src/pn_expressions`.
    using .ToyFormulas: Orbit, Paper, at
    using .Homogeneity: Rescaled, scaling
    using PostNewtonian: PostNewtonian, @formulas, expansion

    @formulas module Mistakes
    import ..ToyFormulas.Vocabulary: c, v, x
    iscompatible(binary, approximation) = true
    @pn_expression right = x^5 * @pn_expansion(1 + v^2 + v^3)
    @pn_expression twice_counted = x^5 * @pn_expansion(1 + (v / c)^2 + (v / c)^3)

    @variable small = v^2
    @pn_expression uncounted = @pn_expansion(1 + small + x^2)

    @pn_expression tidal = x^5 * @pn_expansion(1 + 2x)
    @pn_expression placed = @pn_expansion(1 + x + tidal / c^10)
    @pn_expression unplaced = @pn_expansion(1 + x + tidal)

    @pn_expression right_logarithm = x^5 * @pn_expansion(1 + v^2 + v^6 * ln(16x))
    @pn_expression twice_counted_logarithm =
        x^5 * @pn_expansion(1 + (v / c)^2 + (v / c)^6 * ln(16x))
    end

    pn = at(6; replacements=(Paper.a₆ => -239,))
    series(q) = v -> expansion(q, Binary(Orbit(promote(0.6, 0.4, v)...)), pn)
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

    # Arithmetic acts on both values of the test's number, and a logarithm is that of the
    # value at `v`.
    a = Rescaled(2.2, 2.0)
    @test a * a / 2 === Rescaled(2.2 * 2.2 / 2, 2.0 * 2.0 / 2)
    @test log(a) === Rescaled(log(2.0), log(2.0))

    # With its logarithm held fixed, a correct series scales, and a mistaken one does not.
    @test close(scaling(series(Paper.log_at_3PN), 0.23), 0)
    @test close(scaling(series(Paper.log_at_4PN), 0.23), 0)
    @test close(scaling(series(Mistakes.right_logarithm), 0.23), 10)
    @test scaling(series(Mistakes.twice_counted_logarithm), 0.23) === nothing
end

@testitem "A formula module imports `c`, `G`, `swapped`, and `aligned`" setup = [
    ToyFormulas
] begin
    # The first statements of a formula module import the predicates of the conventions,
    # `c` and `G` from the vocabulary, and `swapped` and `aligned` from the package, each
    # of the last four only if it exists when the module is made and only if the body of
    # the module neither defines nor imports it.  This item makes a module after the
    # package has loaded, which has all of them as the package's own; a module that
    # defines `c` and `G`, and one that imports another quantity as `c`, which keep their
    # own; and it reads the vocabulary, made before any of the four exist, and the
    # formula module of `Quasicircular`, made after all of them.  Every comparison is of
    # identity.  A failure means that a paper's formula would read a `c` that is not the
    # one it names, or that a module could not be made.
    using PostNewtonian: PostNewtonian, @formulas, PNVariables, QuasicircularVariables

    @formulas module Plain
    iscompatible(binary, approximation) = true
    end

    @formulas module OwnConstants
    iscompatible(binary, approximation) = true
    "A speed of light of the module's own."
    @variable c::PNExpansionVariable{-1} = 1
    @variable G = 1
    end

    @formulas module ImportedSpeed
    import ..ToyFormulas.Vocabulary: c
    iscompatible(binary, approximation) = true
    end

    shared = (:c, :G, :swapped, :aligned, :isharmonic, :isadm)
    shared = (shared..., :isconservednormcovariant, :iscanonicalnewtonwigner)
    for name ∈ shared
        @test getglobal(Plain, name) === getglobal(PostNewtonian, name)
    end

    @test parentmodule(OwnConstants.c) === OwnConstants
    @test parentmodule(OwnConstants.G) === OwnConstants
    @test OwnConstants.swapped === PostNewtonian.swapped
    @test ImportedSpeed.c === ToyFormulas.Vocabulary.c !== PostNewtonian.c
    @test ImportedSpeed.G === PostNewtonian.G

    @test parentmodule(PNVariables.c) === PNVariables
    @test !isdefined(PNVariables, :swapped) && !isdefined(PNVariables, :aligned)
    @test QuasicircularVariables.c === PostNewtonian.c
    @test QuasicircularVariables.swapped === PostNewtonian.swapped
    @test QuasicircularVariables.aligned === PostNewtonian.aligned

    # Only the statements of the module's own body are read, so a `c` defined in a file
    # that the module includes is refused, as stated in the docstring of `@formulas`.
    file = joinpath(mktempdir(), "speed.jl")
    write(file, "@variable c::PNExpansionVariable{-1} = 1\n")
    page = Meta.parse(
        "@formulas module Included\n" *
        "iscompatible(binary, approximation) = true\n" *
        "include($(repr(file)))\nend",
    )
    @test_throws "already declared as an import" Core.eval(@__MODULE__, page)
end
