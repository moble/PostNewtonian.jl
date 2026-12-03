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
