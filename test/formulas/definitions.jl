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
