@testitem "Each form of a definition makes the quantity that it describes" setup = [
    ToyFormulas
] begin
    # Section 3.2 of the plan lists the forms of a definition, and the module below has
    # one of each: a variable with a formula and without one, a variable that states its
    # power of `1/c`, a PN expression, one that is declared first and given its formula
    # later, a formula for one kind of binary, a second name, the label of an equation, and
    # a family with an explicit member and a general one.  The item checks what each form
    # made: the kind of the quantity, its name and its module, the names that are bound to
    # it, and its value, which is a whole number in each case, so the comparisons are exact.
    using .ToyFormulas: Separated, at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, Variable, PNExpansionVariable
    using PostNewtonian: PNExpression, Family, c⁻¹exponent, ascii_name, unicode_name
    using PostNewtonian: MissingVariable

    # The formatter is turned off, so that each form stays as the docstring writes it.
    #! format: off
    @pn_reference module Forms
    import ..Separated
    iscompatible(binary, approximation) = true
    @variable plain = 3
    @variable open
    @variable counted::PNExpansionVariable{2} = 5
    @pn_expression series = @pn_expansion(1 + counted)
    @pn_expression later
    @pn_expression uses_later = 1 + later
    @pn_expression later = 7
    @variable special = 1
    @variable special(binary::Binary{<:Separated}) = 2
    "The longitude of pericenter."
    @variable ϖ, varpi = 4
    @pn_expression eq="4_6" labeled = 6
    @pn_expression eq="4_7a" family[1, 2] = 8
    @pn_expression family[i, j] = i + j
    @variable σ[ℓ] = ℓ
    end
    #! format: on

    binary, pn = orbit(), at(1)

    @test Forms.plain isa Variable
    @test supertype(typeof(Forms.plain)) === Variable
    @test nameof(Forms.plain) === :plain
    @test parentmodule(Forms.plain) === Forms
    @test Forms.plain(binary, pn) === 3.0

    @test Forms.open isa Variable
    @test_throws MissingVariable Forms.open(binary, pn)

    @test Forms.counted isa PNExpansionVariable{2}
    @test c⁻¹exponent(Forms.counted) === 2
    @test c⁻¹exponent(Forms.plain) === nothing

    @test Forms.series isa PNExpression
    @test Forms.series(binary, pn) === 6.0
    @test Forms.series(binary, at(1//2)) === 1.0

    # A formula that is given later serves a formula that named the quantity before.
    @test Forms.later(binary, pn) === 7.0
    @test Forms.uses_later(binary, pn) === 8.0

    @test Forms.special(binary, pn) === 1.0
    @test Forms.special(Binary(Separated(0.6, 0.4, 0.23, 20.0)), pn) === 2.0

    # A second name is the same quantity.  The pair is recorded, and a docstring in front
    # of the definition is attached to both names.
    @test Forms.varpi === Forms.ϖ
    @test nameof(Forms.varpi) === :ϖ
    @test ascii_name(:ϖ) === :varpi
    @test unicode_name(:varpi) === :ϖ
    docstrings = Base.Docs.meta(Forms)
    for name ∈ (:ϖ, :varpi)
        text = docstrings[Base.Docs.Binding(Forms, name)].docs[Union{}].text[1]
        @test text == "The longitude of pericenter."
    end

    # A label is another name in the module, and it is not recorded as a spelling.
    @test Forms.Eq_4_6 === Forms.labeled
    @test Forms.Eq_4_7a === Forms.family[1, 2]
    @test unicode_name(:Eq_4_6) === :Eq_4_6

    @test Forms.family isa Family
    @test Forms.family[1, 2](binary, pn) === 8.0
    @test Forms.family[3, 4](binary, pn) === 7.0
    @test Forms.σ[3] isa Variable
    @test Forms.σ[3](binary) === 3.0
end

@testitem "A quantity is declared once, however often it is defined" setup = [ToyFormulas] begin
    # A quantity is the one instance of a type that its first definition declares.  A later
    # definition of the same quantity must not declare it again, because Julia refuses to
    # overwrite a method while a package is precompiled, and the declaration of a type
    # defines its constructor.  A definition must also survive being evaluated a second
    # time, which is what Revise does to an edited file.  This item evaluates a block of
    # definitions twice in one module and checks that the quantities are the same objects
    # and that no method of `formula` was added.  It then reads the code that a definition
    # expands to, which declares a type for a new quantity and not for one that exists.
    #
    # A kind that is stated again has to be the kind that the quantity has, because a
    # power of `1/c` that was silently ignored would truncate a series at the wrong order.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, formula, PNExpansionVariable

    sandbox = Module()
    Core.eval(sandbox, :(using PostNewtonian: @variable, @pn_expression, @pn_expansion))
    Core.eval(sandbox, :(using PostNewtonian: PNExpansionVariable))
    definitions = quote
        @variable k::PNExpansionVariable{1} = 2
        @pn_expression s
        @pn_expression s = @pn_expansion(1 + k)
        @pn_expression members[1] = 1
        @pn_expression members[2] = 2
        @variable ϰ, kappa = 5
    end
    evaluated() = Core.eval(sandbox, Expr(:toplevel, definitions.args...))

    evaluated()
    names = (:k, :s, :members, :ϰ, :kappa)
    first = map(name -> getglobal(sandbox, name), names)
    types = map(typeof, first)
    count = length(methods(formula))
    @test sandbox.s(orbit(), at(1)) === 3.0

    evaluated()
    @test all(map((name, q) -> getglobal(sandbox, name) === q, names, first))
    @test map(name -> typeof(getglobal(sandbox, name)), names) === types
    @test length(methods(formula)) == count
    @test sandbox.s(orbit(), at(1)) === 3.0
    @test sandbox.members[2](orbit(), at(1)) === 2.0

    declares(definition) = occursin("struct", string(macroexpand(sandbox, definition)))
    @test declares(:(@variable new = 1))
    @test declares(:(@pn_expression fresh[1] = 1))
    @test !declares(:(@variable k = 3))
    @test !declares(:(@pn_expression s = 4))
    @test !declares(:(@pn_expression members[3] = 3))

    # The same kind again is accepted, and another kind is an error when it is evaluated.
    Core.eval(sandbox, :(@variable k::PNExpansionVariable{1} = 2))
    @test sandbox.k isa PNExpansionVariable{1}
    @test_throws "`k` was not defined as a `PNExpansionVariable{2}`" Core.eval(
        sandbox, :(@variable k::PNExpansionVariable{2} = 2)
    )

    # Julia lets a module add to a name that is its own or that it has by `import`.  A name
    # that is there only because a module that it is `using` exports it is defined anew.
    # A definition follows the same rule, so that a paper does not give the vocabulary's
    # quantity a formula by defining a quantity of its own under the same name.
    library = Core.eval(sandbox, :(module Library
    using PostNewtonian: @variable
    export w, y
    @variable w = 1
    @variable y
    end))
    exported = Core.eval(sandbox, :(module Exported
    using PostNewtonian: @variable
    using ..Library
    @variable w = 2
    end))
    imported = Core.eval(sandbox, :(module Imported
    using PostNewtonian: @variable
    import ..Library: y
    @variable y = 3
    end))
    @test exported.w !== library.w
    @test parentmodule(exported.w) === exported
    @test (library.w(orbit()), exported.w(orbit())) === (1.0, 2.0)
    @test imported.y === library.y
    @test library.y(orbit()) === 3.0
end

@testitem "A name in a formula is a quantity, unless the formula makes it local" setup = [
    ToyFormulas
] begin
    # Section 3.2 of the plan lists what each thing written in a formula means, and this
    # item has one formula for each line of that table.  The state stores `M₁ = 0.6`,
    # `M₂ = 0.4`, and `v = 0.23`, and each expected value is the same arithmetic done by
    # hand, so the comparisons are exact.  A failure means that a name was read as
    # something other than what the table gives, which would change the value of a formula
    # with no error.
    #
    # Which bare names are quantities is settled when a definition is expanded.  A bare
    # name that is defined below the formula is therefore not a quantity there, and the
    # formula raises an error at its first call.  A name in call position, or with a module
    # in front, is found when the code runs, and may be defined below.
    using .ToyFormulas: ToyFormulas, Separated, at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, swapped

    @pn_reference module Names
    import ..ToyFormulas: ToyFormulas, Vocabulary, Vectors, Orbit, Separated
    import ..ToyFormulas.Vocabulary: M₁, M₂, M, ν, v, x
    import ..ToyFormulas.Vectors: λ̂
    import PostNewtonian: swapped
    import Base: sum, (:)
    iscompatible(binary, approximation) = true

    @variable bare = M₁ - M₂
    @variable assigned = (ν=5; ν + 1)
    @variable looped = sum(v * k for k ∈ 1:3) + sum(x for x ∈ 1:3)
    @variable closed = (twice(M) = 2M; twice(3))
    @pn_expression index[ν] = ν + 1
    @variable with_module = Vocabulary.M₂ + ToyFormulas.Vocabulary.M₁
    @variable the_binary = binary.state.v
    @variable the_approximation = coordinates(approximation) isa Harmonic ? 1 : 2
    @variable component = λ̂.y + Vectors.n̂.x + (2λ̂).y
    @variable elsewhere = M₁(swapped(binary))
    @pn_expression as_function = M₁(binary, approximation) + M₂(binary)
    @pn_expression larger = M₁ < M₂ ? larger(swapped(binary)) : M₁ + 0
    @pn_expression smaller = M₁ + 0
    @pn_expression smaller(binary::Binary{<:Separated}) = smaller(swapped(orbit(binary)))
    orbit(binary) = Binary(Orbit(binary.state.M₁, binary.state.M₂, binary.state.v))

    # Names that a formula binds in other ways, and a call that has a block.
    @variable field = (ν=1,).ν + ν
    @variable default = (root(x=4) = x^(1 / 2); root())
    @variable block = sum(
        each(1:3) do k
            k * ν
        end,
    )
    each(f, range) = Base.map(f, range)

    # A quantity that is named with a module or with an index, called on another binary.
    @pn_expression module_call = Vocabulary.M₁(swapped(binary), approximation) + 0
    @pn_expression member_call = lower[2](swapped(binary), approximation) + 1

    @pn_expression called_above = below(swapped(binary)) + 1
    @pn_expression module_above = Names.below + 1
    @pn_expression member_above = lower[2] + 1
    @pn_expression bare_above = below + 1
    @pn_expression below = M₁
    @pn_expression lower[n] = n
    end

    binary, pn = orbit(), at(1)
    value(q) = q(binary, pn)

    @test value(Names.bare) === 0.6 - 0.4
    @test value(Names.assigned) === 6.0
    @test value(Names.looped) === (0.23 * 1 + 0.23 * 2 + 0.23 * 3) + 6
    @test value(Names.closed) === 6.0
    @test value(Names.index[3]) === 4.0
    @test value(Names.with_module) === 0.4 + 0.6
    @test value(Names.the_binary) === 0.23
    @test value(Names.the_approximation) === 1.0
    @test Names.the_approximation(binary, at(1; coordinates=ADM())) === 2.0
    @test value(Names.component) === 4.0
    @test value(Names.elsewhere) === 0.4
    @test value(Names.as_function) === 0.6 + 0.4

    # The field of a named tuple hides nothing, so the `ν` outside it is the quantity.  A
    # default value binds its name, so the root is that of 4, and not the declared root of
    # the quantity `x`.  A call with a block stays a call of the function that is written.
    ν = 0.6 * 0.4
    @test value(Names.field) === 1 + ν
    @test value(Names.default) === 2.0
    @test value(Names.block) === ν + 2ν + 3ν
    @test value(Names.module_call) === 0.4
    @test value(Names.member_call) === 3.0

    # A formula may call its own quantity on another binary, whether the quantity is being
    # declared by that definition or exists already.
    @test Names.larger(swapped(binary), pn) === 0.6
    @test Names.smaller(Binary(Separated(0.6, 0.4, 0.23, 20.0)), pn) === 0.4

    @test value(Names.called_above) === 0.4 + 1
    @test value(Names.module_above) === 0.6 + 1
    @test value(Names.member_above) === 3.0
    @test_throws MethodError value(Names.bare_above)
end

@testitem "A power that is a ratio is a whole power of a root" setup = [ToyFormulas] begin
    # `x^(3 / 2)` is the cube of the square root of `x`.  For a quantity that declares its
    # square root, as `x` declares `v`, the root is that quantity, so that no root is
    # computed and the term has the power of the declared root.  For one without a declared
    # root, the root is computed.  A power with the denominator 3 is a power of the cube
    # root, as Kidder (1995) writes `(mω)^(2/3)` for a quantity of the power 3.
    #
    # An exponent that divides by 2 and has an index in it, as in `x^(ℓ/2 - 1)`, is
    # multiplied through as it would be by hand, so it is the power `ℓ - 2` of the declared
    # root.  That is done only for a bare name of a quantity with a declared root.  Any
    # other base is left to the arithmetic, which takes a root only where the exponent is
    # not whole, so `v^(ℓ/2)` is `v^2` for `ℓ = 4` and an error for `ℓ = 3`.
    #
    # The declared root is compared exactly with powers of `v`, and a computed root to a
    # few rounding errors.  The position of each coefficient in its series shows the power
    # of `1/c` that the term was given.  The rule for an exponent is also checked on the
    # expressions themselves, so that each shape of exponent is seen to be read rightly.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, expansion, NoTerm
    using PostNewtonian: divisor, multiplied

    @pn_reference module Powers
    import ..ToyFormulas: Vocabulary
    import ..ToyFormulas.Vocabulary: ν, v, x
    iscompatible(binary, approximation) = true
    @variable outside = x^(3 / 2) + √x + x^(-1 / 2)
    @pn_expression inside = @pn_expansion(x^(3 / 2) + √x)
    @pn_expression with_module = @pn_expansion(1 + Vocabulary.x^(3 / 2))
    @variable of_a_field = √(binary.state.v)
    @variable computed = ν^(3 / 2)
    @variable mω::PNExpansionVariable{3} = v^3
    @pn_expression cube_root = @pn_expansion(1 + (mω)^(2 / 3) + mω^(1 / 3))
    @pn_expression general[ℓ] = @pn_expansion(1 + x^(ℓ / 2 - 1))
    @pn_expression shifted[ℓ] = @pn_expansion(1 + x^((ℓ - 1) / 2))
    @pn_expression undeclared[ℓ] = @pn_expansion(1 + v^(ℓ / 2))
    @pn_expression qualified[ℓ] = @pn_expansion(1 + Vocabulary.x^(ℓ / 2 - 1))
    @pn_expression odd = @pn_expansion(1 + √v)
    end

    binary, pn = orbit(), at(2)
    ν, v = 0.6 * 0.4, 0.23

    @test Powers.outside(binary) === v^3 + v + 1 / v
    @test expansion(Powers.inside, binary, pn).coefficients === (NoTerm(), v, NoTerm(), v^3)

    # A quantity that is named with its module has its declared root as well, which is
    # found when the code runs, and what is not a quantity has the root of its value.
    @test expansion(Powers.with_module, binary, pn).coefficients ===
        (1.0, NoTerm(), NoTerm(), v^3)
    @test Powers.of_a_field(binary) === sqrt(v)
    @test Powers.computed(binary) ≈ sqrt(ν)^3 rtol = 4eps()

    cube_root = expansion(Powers.cube_root, binary, pn).coefficients
    @test cube_root[1] === 1.0
    @test cube_root[2] ≈ v rtol = 4eps()
    @test cube_root[3] ≈ v^2 rtol = 4eps()
    @test length(cube_root) == 3

    # `x^(ℓ/2 - 1)` is `v^(ℓ - 2)`: `v^2` for `ℓ = 4`, with the power 2, and `v^3` for
    # `ℓ = 5`, with the power 3.  `x^((ℓ - 1)/2)` is `v^(ℓ - 1)`.  No root is computed, so
    # the comparisons are exact, and the index is in the type, so each call is inferred.
    fourth = @inferred expansion(Powers.general[4], binary, pn)
    fifth = @inferred expansion(Powers.general[5], binary, pn)
    shifted = @inferred expansion(Powers.shifted[4], binary, pn)
    @test fourth.coefficients === (1.0, NoTerm(), v^2)
    @test fifth.coefficients === (1.0, NoTerm(), NoTerm(), v^3)
    @test shifted.coefficients === (1.0, NoTerm(), NoTerm(), v^3)

    # `v` has no declared root, so `v^(ℓ/2)` is left to the arithmetic: `v^2` for `ℓ = 4`,
    # and for `ℓ = 3` an error, because `v^(3/2)` is not a term of a series in `1/c`.  A
    # name with its module is left to the arithmetic as well, which computes one root for
    # `ℓ = 5` and puts the term at the same power.
    undeclared = @inferred expansion(Powers.undeclared[4], binary, pn)
    @test undeclared.coefficients === (1.0, NoTerm(), v^2)
    @test_throws "square root of a term in 1/c^1" Powers.undeclared[3](binary, pn)
    @test expansion(Powers.qualified[4], binary, pn).coefficients === (1.0, NoTerm(), v^2)
    qualified = @inferred expansion(Powers.qualified[5], binary, pn)
    @test qualified.coefficients[4] ≈ v^3 rtol = 4eps()
    @test length(qualified.coefficients) == 4

    # The rule on the expressions: the number that an exponent divides by, and the
    # exponent times that number.  A sum divides by a number if each of its terms that is
    # divided is divided by that number.
    for (exponent, doubled) ∈ (
        (:(ℓ / 2 - 1), :(ℓ - 2)),
        (:((ℓ - 1) / 2), :(ℓ - 1)),
        (:(ℓ / 2), :ℓ),
        (:(-ℓ / 2), :(-ℓ)),
        (:(-(ℓ / 2)), :(-ℓ)),
        (:(1 / 2 - ℓ), :(1 - 2 * ℓ)),
        (:(ℓ * m / 2), :(ℓ * m)),
        (:(ℓ / 2 + m / 2 - 3), :(ℓ + m - 6)),
        (:(ℓ / 2 - (m - 1)), :(ℓ - (2 * m - 2))),
    )
        @test divisor(exponent) == 2
        @test multiplied(exponent, 2) == doubled
    end
    @test divisor(:(ℓ / 3 - 1)) == 3
    for exponent ∈ (:(ℓ / 2 + m / 3), :(ℓ / 2 * m), :(ℓ - 1), :(2ℓ), :(ℓ / n), :ℓ, 2)
        @test divisor(exponent) === nothing
    end

    # A term of an odd power has no square root that is a term of a series in `1/c`.
    @test_throws ArgumentError Powers.odd(binary, pn)
end

@testitem "The terms of chosen orders are taken from a series" setup = [ToyFormulas] begin
    # `terms(q, first, last)` takes part of a series from a paper that prints more of it,
    # so that no term is added twice.  The energy `E` of the toy paper has terms at 0PN,
    # 1PN, 2PN, and 3PN.  This item takes ranges and lists of them, from the series on the
    # binary and from the series on the binary with its bodies exchanged, as the package
    # will take the terms that a paper prints for one body only.  Each result is compared
    # exactly with the coefficients of the whole series.  The orders are written as
    # literals, which the macro gives to the compiler, so each call must be inferred.
    using .ToyFormulas: Paper, at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, expansion, NoTerm, swapped

    @pn_reference module Selected
    import ..ToyFormulas.Paper: E
    import ..ToyFormulas.Modes: H
    import PostNewtonian: swapped
    iscompatible(binary, approximation) = true
    @pn_expression middle = @pn_expansion(terms(E, 1, 2))
    @pn_expression ends = @pn_expansion(terms(E, (0, 3)))
    @pn_expression halves = @pn_expansion(terms(H[2, 1], 1 / 2, 3 / 2))
    @pn_expression half = @pn_expansion(terms(H[2, 1], (3 / 2,)))
    @pn_expression both = @pn_expansion(E + terms(E(swapped(binary)), 1, 2))
    end

    binary = orbit()
    pn = at(3; replacements=(Paper.a₆ => -239,))
    whole = expansion(Paper.E, binary, pn).coefficients
    series(q) = (@inferred expansion(q, binary, pn)).coefficients
    N = NoTerm()

    @test series(Selected.middle) === (N, N, whole[3], N, whole[5])
    @test series(Selected.ends) === (whole[1], N, N, N, N, N, whole[7])

    modes = expansion(Selected.H[2, 1], binary, pn).coefficients
    @test series(Selected.halves) === (N, modes[2], N, modes[4])
    @test series(Selected.half) === (N, N, N, modes[4])

    # The energy is symmetric in the two bodies, so the terms taken from the exchanged
    # binary double the 1PN and 2PN terms.
    exchanged = expansion(Paper.E, swapped(binary), pn).coefficients
    @test series(Selected.both) ===
        (whole[1], N, whole[3] + exchanged[3], N, whole[5] + exchanged[5], N, whole[7])
end

@testitem "What a definition cannot be is an error when it is expanded" setup = [
    ToyFormulas
] begin
    # A mistake in a definition should stop the load of its page with a message that names
    # what is wrong, and should not wait for the first call.  Each line below is a
    # definition that cannot be, expanded in the toy module in which its mistake arises,
    # with words that the message has to contain.  Nothing is evaluated, so the modules are
    # left as they were.  A failure means that a mistake has become silent, or that its
    # message no longer names it.
    using .ToyFormulas: Paper, Modes
    using PostNewtonian: @variable, @pn_expression, @pn_expansion, PNExpansionVariable

    refused = [
        # What a definition is.
        (Paper, :(@variable 1 = 2)) => "the target of a definition is",
        (Paper, :(@variable eq = "1" t = 1 extra)) => "got 3 arguments",
        (Paper, :(@variable label = "4_6" t = 1)) => "the one keyword of a definition is",
        (Paper, :(@variable eq = 4_6 t = 1)) => "a label is a string",
        (Paper, :(@variable eq = "4.6" t = 1)) => "a label is a string",
        (Paper, :(@variable eq = "" t = 1)) => "a label is a string",
        (Paper, :(@variable t, τ = 1)) => "the ASCII spelling of the first",
        (Paper, :(@variable t[k + 1] = 1)) => "an index of `t`",
        (Paper, :(@pn_expression t::PNExpansionVariable{2} = 1)) => "states its kind",
        # What the name already is.
        (Paper, :(@variable iscompatible = 1)) => "which is not a quantity",
        (Paper, :(@variable E = 1)) => "`E` is not a `Variable`",
        (Paper, :(@pn_expression ν = 1)) => "`ν` is not a `PNExpression`",
        (Paper, :(@pn_expression Eq_483 = 1)) => "`Eq_483` is another name of `ℱ`",
        (Paper, :(@pn_expression E[1] = 1)) => "which is not a family of quantities",
        (Modes, :(@pn_expression H = 1)) => "which is not a quantity",
        (Modes, :(@pn_expression H[1] = 1)) => "a member of `H` has 2 indices; got 1",
        (Modes, :(@pn_expression eq = "9" H[ℓ, m] = 1)) => "a label belongs to one",
        # What another module's quantity can be given.
        (Paper, :(@pn_expression r)) => "it cannot be declared",
        (Paper, :(@pn_expression r, separation = 1)) => "it cannot be declared",
        (Paper, :(@variable ν::PNExpansionVariable{2} = 1)) => "it cannot be declared",
        # What a formula can hold.
        (Paper, :(@variable t = 2E)) => "names only variables",
        (Paper, :(@variable t = @pn_expansion(1 + x))) => "cannot have an `@pn_expansion`",
        (Paper, :(@pn_expression t = @pn_expansion(@pn_expansion(x)))) => "inside another",
        (Paper, :(@pn_expression t = @pn_expansion(1, x))) => "takes one series",
        (Paper, :(@pn_expression t = t + 1)) => "names `t` itself",
        (Paper, :(@pn_expression t = √t)) => "names `t` itself",
        (Paper, :(@pn_expression t = 1 + t(binary))) => "names `t` itself",
        (Paper, :(@pn_expression t = 1 + t(binary, approximation))) => "names `t` itself",
        (Paper, :(@variable t = 2.5ν)) => "the decimal literal `2.5`",
        (Paper, :(@pn_expansion(1 + x))) => "has no meaning anywhere else",
    ]
    for ((mod, definition), message) ∈ refused
        @test_throws message macroexpand(mod, definition)
    end
    @test !isdefined(Paper, :t)

    # The same mistakes that are found only when the code runs: a PN expression that
    # reaches the formula of a variable through a module, or as a member of a family.
    @test macroexpand(Paper, :(@variable t = Paper.E + 1)) isa Expr
    using .ToyFormulas: at, orbit
    using PostNewtonian: named, called, Variable
    @test_throws "names only variables" named(Variable, Paper.E, orbit(), at(1))
    @test_throws "names only variables" called(Variable, Modes.H[2, 2], orbit(), at(1))
end

@testitem "Outside a reference module, a number that Julia would round is an error" setup = [
    ToyFormulas
] begin
    # The file of a state gives the variables that are supplied from what the state stores,
    # and it is not a reference module, so its arithmetic is Julia's own.  The same macros
    # work there.  They raise an error for a ratio of two whole numbers, for an irrational
    # constant, and for a decimal, each of which Julia's arithmetic would round to a
    # `Float64` before it met the numbers of the binary.  The formula below, of the kind
    # that such a file holds, gives the toy vocabulary's `Λ` for one kind of binary, and no
    # domain is checked, because the module has none.  The state is this item's own, so
    # that the formula reaches no other item.
    using .ToyFormulas: Vocabulary, at, orbit
    using PostNewtonian: PostNewtonian, @variable, @pn_expression, BinaryState
    using PostNewtonian: MissingVariable

    struct Stretched{T} <: BinaryState{3,T}
        M₁::T
        M₂::T
        v::T
    end
    PostNewtonian.vocabulary(::Type{<:Stretched}) = Vocabulary

    module StateFile
    using PostNewtonian: @variable, Binary
    import ..Stretched, ..Vocabulary
    import ..Vocabulary: Λ, M₁
    @variable Λ(binary::Binary{<:Stretched}) = 3 * binary.state.M₂ + M₁
    end

    @test Vocabulary.Λ(Binary(Stretched(0.6, 0.4, 0.23))) === 3 * 0.4 + 0.6
    @test_throws MissingVariable Vocabulary.Λ(orbit(), at(1))

    refused = [
        :(@variable t = M₁ / 3 + 1 / 3) => "the ratio `1 / 3` would be rounded",
        :(@variable t = 2π * M₁) => "the constant `π` would be rounded",
        :(@variable t = 0.5 * M₁) => "the decimal literal `0.5`",
    ]
    for (definition, message) ∈ refused
        @test_throws message macroexpand(StateFile, definition)
    end
    @test macroexpand(StateFile, :(@variable t = M₁ / 3)) isa Expr
end

@testitem "A decimal is an error unless `@decimals` allows it" setup = [ToyFormulas] begin
    # A decimal literal in a formula is an error, so that nobody writes `12.0` for `12`.
    # A formula that its paper prints with decimals, such as the coefficients of a fit,
    # is marked with `@decimals`, and each decimal is then the ratio that was typed, and not
    # the `Float64` nearest to it.  The first part checks that ratio for several literals,
    # exactly.  The second evaluates formulas with decimals in `BigFloat` and compares them
    # with the same decimals parsed at that precision, to 70 digits; a decimal that had
    # passed through a `Float64` would differ in the seventeenth.
    using .ToyFormulas: at, orbit
    using PostNewtonian: PostNewtonian, @pn_reference, written_decimal, @decimals

    @test written_decimal(5.3) === 53//10
    @test written_decimal(153.8803) === 1538803//10000
    @test written_decimal(-2.5) === -5//2
    @test written_decimal(12.0) === 12//1
    @test written_decimal(1e-3) === 1//1000
    @test written_decimal(2.5e6) === 2500000//1
    @test written_decimal(0.0) === 0//1
    @test_throws "more than 15 significant digits" written_decimal(0.1 + 0.2)
    @test_throws "is not a decimal" written_decimal(1.5f0)
    @test_throws "fit in an `Int`" written_decimal(1e25)

    @pn_reference module Fit
    import ..ToyFormulas.Vocabulary: ν, x
    iscompatible(binary, approximation) = true
    @decimals @variable whole = 153.8803 * ν - 0.1
    @variable one = @decimals(153.8803)ν
    @pn_expression series = @decimals @pn_expansion(1 + 2.5x + 0.001x^2)
    @decimals const tenth = 0.1
    end

    setprecision(BigFloat, 256) do
        binary, pn = orbit(BigFloat), at(2)
        ν, x = big"0.6" * big"0.4", big"0.23"^2
        @test Fit.whole(binary) ≈ big"153.8803" * ν - big"0.1" rtol = 1e-70
        @test Fit.one(binary) ≈ big"153.8803" * ν rtol = 1e-70
        @test Fit.series(binary, pn) ≈ 1 + big"2.5" * x + big"0.001" * x^2 rtol = 1e-70
    end
    @test Fit.tenth === 1//10

    # The refusal gives the place of the decimal and what to write there.
    message = try
        macroexpand(Fit, :(@variable t = 12.0ν))
    catch e
        sprint(showerror, e)
    end
    @test occursin("the decimal literal `12.0`", message)
    @test occursin(r"definitions\.jl:\d+", message)
    @test occursin("`@decimals`", message)
end
