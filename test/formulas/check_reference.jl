@testitem "A strict number is a `BigFloat` that refuses to be rounded" begin
    # A `Strict` stores a `BigFloat`, performs each operation as `BigFloat` does, and
    # combines only with exact numbers: integers, rationals, and irrational constants.  This
    # item checks every operation of `Strict` on numbers made from an integer, a rational,
    # and `π`, against the same operation in `BigFloat`, with an integer power both literal
    # and not, as in `x^ℓ`, `exp` of a complex number and of a `QuatVec`, as the frame of a
    # binary needs, and a whole power of a complex number, as the modes of high `ℓ` need,
    # including one given as a `Bool`.  The comparisons are exact, because the two perform
    # the same operations.  It then checks that a float of any precision, `BigFloat`
    # included, raises an error when it meets a `Strict`, so that a single rounded number
    # anywhere in a formula is detected, however small its rounding.
    using PostNewtonian: Strict
    using Quaternionic: QuatVec, components

    exact(x) = Strict(x).value
    for (x, y) ∈ ((3, 1 // 7), (2 // 5, π), (π, 4))
        a, b = Strict(x), Strict(y)
        for operation ∈ (+, -, *, /, ^)
            @test operation(a, b) isa Strict
            @test operation(a, b).value == operation(exact(x), exact(y))
        end
        for operation ∈ (+, -, *, /)
            @test operation(a, y).value == operation(x, b).value == operation(a, b).value
        end
        @test (a^3).value == exact(x)^3
        @test (a^-2).value == exact(x)^-2
        n = 3
        @test (a^n).value == exact(x)^n
        for f ∈ (-, sqrt, cbrt, log, exp, sin, cos, abs)
            @test f(a).value == f(exact(x))
        end
        for comparison ∈ (==, <, <=, isless)
            @test comparison(a, b) == comparison(exact(x), exact(y))
        end
        @test isfinite(a)
        @test float(a) === a
    end
    @test π + Strict(1) isa Strict
    @test float(Strict) === Strict

    z = exp(Complex(Strict(3 // 7), Strict(π)))
    @test (real(z).value, imag(z).value) == reim(exp(Complex(exact(3 // 7), exact(π))))
    q = exp(QuatVec(Strict(3 // 7), Strict(π), Strict(1)))
    @test map(c -> c.value, components(q)) ==
        components(exp(QuatVec(exact(3 // 7), exact(π), exact(1))))
    for n ∈ (20, -3)
        w = Complex(Strict(3 // 7), Strict(π))^n
        @test (real(w).value, imag(w).value) == reim(Complex(exact(3 // 7), exact(π))^n)
    end
    @test z^true === z
    @test z^false == 1

    # Julia reports a failed promotion with either of two errors.  Base raises a number to
    # a rational power through a `Float64` exponent, which is refused too.
    Refused = Union{ErrorException,MethodError}
    for float ∈ (1.0, 1.0f0, big(1.0))
        @test_throws Refused Strict(1) + float
        @test_throws Refused float * Strict(1)
        @test_throws MethodError Strict(float)
    end
    @test_throws Refused Strict(2)^(1 // 7)
end

@testitem "A sound formula module upholds the contract of a reference module" setup = [
    ToyFormulas, ToyStates
] begin
    # `check_reference` evaluates every formula of a module on the samples inside its
    # domain, in `Float64`, in `BigFloat`, and in the strict number type, and requires
    # every formula to raise `IncompatibleBinary` on the samples outside.  The module here
    # has each kind of formula that a reference module in `src/references` has: a
    # variable, a PN expression that uses an open coefficient, which the approximation
    # replaces, a family of modes `H` with two members written out and a general member, a
    # family `σ` with one index, and a formula that uses `swapped`.  It is sound, so the
    # list of problems must be empty, and `defined_quantities` must give each quantity once,
    # in order of name, with the members of the general formulas for `2 ≤ ℓ ≤ 3`.  The
    # comparisons are exact.  A failure means that `check_reference` reports a problem where
    # there isn't one, or evaluates the wrong formulas.
    using .ToyFormulas: Vocabulary, at, orbit
    using PostNewtonian: @formulas, check_reference, defined_quantities, NoSpins, Bound

    #! format: off
    @formulas module Sound
    import ..ToyFormulas.Vocabulary: M, ν, δ, x, a₆
    iscompatible(binary, approximation) = isnoneccentric(binary)
    @variable twice_the_mass = 2M
    @pn_expression E = -ν * x / 2 * @pn_expansion(1 + (-3/4 - ν/12)x + a₆ * x^3)
    @pn_expression H[2, 2] = @pn_expansion(1 + (-107/42 + 55/42 * ν)x + 2π * x^(3/2))
    @pn_expression H[2, 1] = im/3 * δ * @pn_expansion(x^(1/2))
    @pn_expression H[ℓ, m] = m < 0 ? @pn_expansion((-1)^ℓ * conj(H[ℓ, -m])) : ν * x^ℓ
    @variable σ[ℓ] = (1 - 3ν)^(ℓ - 1) * √(1 - 4ν)
    @variable swapped_difference = δ(swapped(binary))
    end
    #! format: on

    binary = orbit()
    eccentric = Binary(ToyStates.Toy{NoSpins,Bound}(0.25, 1.5))
    pn = at(3; replacements=(Vocabulary.a₆ => -239,))
    @test isempty(check_reference(Sound, binary => pn; outside=(eccentric => pn,), ℓₘₐₓ=3))

    expected = [
        Sound.E,
        (Sound.H[ℓ, m] for ℓ ∈ 2:3 for m ∈ (-ℓ):ℓ)...,
        Sound.swapped_difference,
        Sound.twice_the_mass,
        Sound.σ[2],
        Sound.σ[3],
    ]
    @test defined_quantities(Sound, typeof(binary); ℓₘₐₓ=3) == expected
    @test length(defined_quantities(Sound, typeof(binary))) ==
        3 + sum(2ℓ + 1 for ℓ ∈ 2:8) + 7
end

@testitem "A formula that rounds a number breaks the contract" setup = [ToyFormulas] begin
    # A formula that multiplies by `Base.sqrt(2)`, a `Float64`, evaluates in `Float64` and
    # in `BigFloat`, where the float is promoted silently, but not in the strict number
    # type, so `check_reference` must give exactly one sentence, which gives the formula and
    # the sample.  An approximation that replaces an open coefficient by the float `0.5`
    # rounds a number in the same way, and the sentence must mention the approximation as a
    # possible source.  A function from outside the module that changes the last bit of a
    # `BigFloat` evaluates in every type, so `check_reference` must find that the values in
    # `BigFloat` and in the strict type differ, for a real and for a complex value.  A
    # failure means that a rounded number in a formula, however small its error, would go
    # unnoticed.
    using .ToyFormulas: Vocabulary, at, orbit
    using PostNewtonian: @formulas, check_reference

    lastbit(x) = x isa BigFloat ? nextfloat(x) : x

    #! format: off
    @formulas module Rounding
    import ..ToyFormulas.Vocabulary: ν
    iscompatible(binary, approximation) = true
    @variable rounded = Base.sqrt(2) * ν
    end

    @formulas module Open
    import ..ToyFormulas.Vocabulary: ν, x, a₆
    iscompatible(binary, approximation) = true
    @pn_expression E = ν * @pn_expansion(1 + a₆ * x^3)
    end

    @formulas module LastBit
    import ..ToyFormulas.Vocabulary: ν
    import ..lastbit
    iscompatible(binary, approximation) = true
    @variable real_value = lastbit(ν)
    @variable complex_value = im * lastbit(ν)
    end
    #! format: on

    problems = check_reference(Rounding, orbit() => at(3))
    @test length(problems) == 1
    @test startswith(only(problems), "`Rounding.rounded` failed in the strict number type")
    @test occursin("inside sample 1", only(problems))

    @test isempty(
        check_reference(Open, orbit() => at(3; replacements=(Vocabulary.a₆ => 1//2,)))
    )
    problems = check_reference(Open, orbit() => at(3; replacements=(Vocabulary.a₆ => 0.5,)))
    @test length(problems) == 1
    @test occursin("the approximation replaces a quantity by a float", only(problems))

    @test check_reference(LastBit, orbit() => at(3)) == [
        "`LastBit.complex_value` and `LastBit.real_value` differ between `BigFloat` and " *
        "the strict number type on inside sample 1.",
    ]
end

@testitem "A failing or infinite formula breaks the contract" setup = [ToyFormulas] begin
    # `check_reference` requires each formula to give a finite value of the binary's number
    # type on every sample inside the domain.  A ratio with `M₁ - M₂` in its denominator is
    # infinite for equal masses, an expression that uses the open coefficient `a₆` raises
    # `MissingVariable` unless the approximation replaces it, and a formula whose value is a
    # `Float32` has the wrong number type.  Each must give the one sentence that this item
    # compares, exactly, and the module with `a₆` replaced must not give any.  A failure
    # means that a formula that can't be evaluated, or that is evaluated in the wrong
    # precision, would pass.
    using .ToyFormulas: Orbit, Vocabulary, at, orbit
    using PostNewtonian: @formulas, check_reference

    #! format: off
    @formulas module Failing
    import ..ToyFormulas.Vocabulary: M, M₁, M₂, ν, a₆
    iscompatible(binary, approximation) = true
    @variable ratio = M / (M₁ - M₂)
    @pn_expression open = ν * a₆
    @variable single = Base.Float32(1)
    end
    #! format: on

    equal = Binary(Orbit(0.5, 0.5, 0.23))
    pn = at(3; replacements=(Vocabulary.a₆ => -239,))
    @test check_reference(Failing, equal => pn) == [
        "`Failing.ratio` is not finite on inside sample 1.",
        "`Failing.single` has the number type `Float32` on inside sample 1, whose number " *
        "type is `Float64`.",
    ]
    @test check_reference(Failing, orbit() => at(3)) == [
        "`Failing.open` raised `MissingVariable` for `a₆` on inside sample 1; a quantity " *
        "without a formula is supplied by the approximation of a sample.",
        "`Failing.single` has the number type `Float32` on inside sample 1, whose number " *
        "type is `Float64`.",
    ]
end

@testitem "A domain that is wrong or reads a value breaks the contract" setup = [
    ToyFormulas, ToyStates
] begin
    # The test item of a reference module states which samples are inside the domain of the
    # module and which are outside, so the domain is written twice, and `check_reference`
    # reports where the two disagree.  The toy paper requires harmonic coordinates, so a
    # sample in ADM coordinates given as inside is reported, as is an eccentric sample given
    # as outside of a module that admits every binary.  A formula written by hand, without
    # `@variable`, doesn't check the domain, so on an outside sample it returns a value or
    # raises an error other than `IncompatibleBinary`.  A domain that reads a value of the
    # binary, here `v < 1/2`, depends on more than the types.  Each sentence is compared
    # exactly.  A failure means that a formula could be evaluated outside the domain of its
    # paper without an error.
    using .ToyFormulas: Paper, at, orbit
    using PostNewtonian: PostNewtonian, @formulas, check_reference, NoSpins, Bound, ADM

    #! format: off
    @formulas module Everywhere
    import ..ToyFormulas.Vocabulary: ν
    iscompatible(binary, approximation) = true
    @variable doubled = 2ν
    end

    @formulas module Unguarded
    import ..ToyFormulas.Vocabulary: M₁
    iscompatible(binary, approximation) = isnoneccentric(binary)
    @variable speed
    @variable mass
    PostNewtonian.formula(::typeof(speed), binary::Binary, approximation) = binary.state.v
    PostNewtonian.formula(::typeof(mass), binary::Binary, approximation) =
        M₁(binary, approximation)
    end

    @formulas module ByValue
    import ..ToyFormulas.Vocabulary: v
    iscompatible(binary, approximation) = v(binary) < 1/2
    @variable squared = v^2
    end
    #! format: on

    binary = orbit()
    eccentric = Binary(ToyStates.Toy{NoSpins,Bound}(0.25, 1.5))
    @test check_reference(Everywhere, binary => at(3); outside=(eccentric => at(3),)) ==
        ["Outside sample 1 is inside the domain of `Everywhere`."]
    @test check_reference(Paper, binary => at(3; coordinates=ADM())) == [
        "Inside sample 1 is outside the domain of `Paper`, so its formulas were not " *
        "evaluated on it.",
    ]
    @test check_reference(Unguarded, binary => at(3); outside=(eccentric => at(3),)) == [
        "`Unguarded.mass` raised `MissingVariable` on outside sample 1, where " *
        "`IncompatibleBinary` from `Unguarded` is needed.",
        "`Unguarded.speed` returned a value on outside sample 1.",
    ]
    @test check_reference(ByValue, binary => at(3)) == [
        "The domain of `ByValue` depends on more than the types of inside sample 1; see " *
        "the docstring of `@formulas`.",
    ]
end

@testitem "A formula for one kind of binary needs a sample of that kind" setup = [
    ToyFormulas
] begin
    # A formula may be written for a narrower type of binary than `Binary`, here for a
    # binary of the state `Separated`, which stores the separation.  It is evaluated only
    # on samples of that type, so `check_reference` must report it when the samples don't
    # include one, and not when they do.  A failure means that such a formula would never
    # be evaluated without anyone noticing.
    using .ToyFormulas: Separated, at, orbit
    using PostNewtonian: @formulas, check_reference

    #! format: off
    @formulas module Narrow
    import ..ToyFormulas: Separated
    import ..ToyFormulas.Vocabulary: ν
    iscompatible(binary, approximation) = true
    @variable special = ν
    @variable special(binary::Binary{<:Separated}) = 2ν
    end
    #! format: on

    separated = Binary(Separated(0.6, 0.4, 0.23, 20.0))
    problems = check_reference(Narrow, orbit() => at(3))
    @test length(problems) == 1
    @test startswith(only(problems), "`Narrow.special` is written for `")
    @test occursin("Binary{<:", only(problems)) && occursin("Separated}`", only(problems))
    @test endswith(only(problems), "and the samples don't include one of that type.")
    @test isempty(check_reference(Narrow, orbit() => at(3), separated => at(3)))
end

@testitem "A family with more than two indices is reported" setup = [ToyFormulas] begin
    # `check_reference` evaluates the members of a general formula with one index, `ℓ`,
    # or two, `ℓ` and `m`.  The general formula of a family with three indices is not
    # evaluated, and must be reported in the sentence that this item compares exactly,
    # while a member written out is evaluated as any other quantity.  A failure means that
    # a formula would go unchecked without a word.
    using .ToyFormulas: at, orbit
    using PostNewtonian: @formulas, check_reference, defined_quantities

    #! format: off
    @formulas module Triple
    import ..ToyFormulas.Vocabulary: ν
    iscompatible(binary, approximation) = true
    @variable T[1, 2, 3] = 6ν
    @variable T[a, b, c] = (a + b + c) * ν
    end
    #! format: on

    @test check_reference(Triple, orbit() => at(3)) == [
        "The general member of `Triple.T` has 3 indices, and `check_reference` evaluates " *
        "the members of families with one or two.",
    ]
    @test defined_quantities(Triple, typeof(orbit())) == [Triple.T[1, 2, 3]]
end

@testitem "A module inside a formula module is checked by its own call" setup = [
    ToyFormulas
] begin
    # A module inside a formula module may have a domain of its own, so `check_reference`
    # doesn't enter it, and the test item of a reference module calls it once for each.
    # Here the inner module rounds a number, so the parent's call must give an empty list
    # and the child's must give one sentence, which gives the name of the child after that
    # of its parent.  A call without samples inside the domain, a call on a formula module
    # without any formulas, and a call on a module that is not a formula module each give
    # the sentence compared exactly here.  A failure means that a formula in a submodule
    # could be checked under the wrong domain, or not at all.
    using .ToyFormulas: at, orbit
    using PostNewtonian: @formulas, check_reference

    #! format: off
    @formulas module Parent
    import ..ToyFormulas.Vocabulary: ν
    iscompatible(binary, approximation) = true
    @variable outer = 2ν
    @formulas module Child
    import ...ToyFormulas.Vocabulary: ν
    iscompatible(binary, approximation) = true
    @variable inner = Base.sqrt(2) * ν
    end
    end

    @formulas module Empty
    iscompatible(binary, approximation) = true
    end
    #! format: on

    module NotFormulas end

    @test isempty(check_reference(Parent, orbit() => at(3)))
    problems = check_reference(Parent.Child, orbit() => at(3))
    @test length(problems) == 1
    @test startswith(
        only(problems), "`Parent.Child.inner` failed in the strict number type"
    )
    @test check_reference(Parent) == [
        "`check_reference` was called without samples inside the domain of `Parent`, so " *
        "its formulas were not evaluated.",
    ]
    @test check_reference(Empty, orbit() => at(3)) == [
        "`Empty` doesn't define any formulas, so `check_reference` didn't evaluate " *
        "anything.",
    ]
    @test check_reference(NotFormulas, orbit() => at(3)) == [
        "`NotFormulas` is not a formula module, because it doesn't define `iscompatible`."
    ]
end
