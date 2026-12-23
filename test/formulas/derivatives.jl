@testsnippet KnownDerivatives begin
    # A formula whose derivatives with respect to `v` are known in closed form, written on
    # the toy vocabulary of `ToyFormulas`, whose state `Orbit` stores `M₁`, `M₂`, and `v`:
    # `E = -M₁ x/2 (1 + 3x + 5v³ + 7x² ln x)`, with a logarithm, as the flux at 3PN has.
    # `E′` is its derivative with respect to `v`, and `series_of_E′` puts that derivative
    # inside an expansion.  The coefficients of the first and second derivatives, by the
    # power of `1/c`, are written out by hand from `E`, which equals `-M₁ v²/2 (1 + 3v² +
    # 5v³ + 7v⁴ ln v²)`.
    using PostNewtonian: @formulas, Derivative

    @formulas module Known
    import ..ToyFormulas.Vocabulary: M₁, v, x
    import PostNewtonian: Derivative
    iscompatible(binary, approximation) = true
    @pn_expression E = -M₁ * x / 2 * @pn_expansion(1 + 3x + 5v^3 + 7x^2 * ln(x))
    @pn_expression E′ = Derivative(E, v)
    @pn_expression series_of_E′ = @pn_expansion(E′)
    end

    first_by_hand(m, v) =
        (-m * v, -6m * v^3, -25m * v^4 / 2, -21m * v^5 * log(v^2) - 7m * v^5)
    second_by_hand(m, v) = (-m, -18m * v^2, -50m * v^3, -105m * v^4 * log(v^2) - 77m * v^4)

    # The coefficients of a series without its term at the power 1 of `1/c`, which these
    # formulas do not have.
    present(series) = series.coefficients[[1, 3, 4, 5]]
end

@testitem "A derivative is the derivative of each term of the series" setup = [
    ToyFormulas, KnownDerivatives
] begin
    # `Derivative(q, v)` is evaluated once on dual numbers in `v`, and its series is the
    # series of `q` evaluated in the same way, with the derivative of each coefficient,
    # never with a rule for each kind of term.  This item compares the value and each
    # coefficient with the derivatives of `E` written out by hand, in four number types and
    # at three speeds, and does the same for the derivative written inside an expansion.
    # Each comparison holds to within a few ulps, so `ϵ = 8eps(T)` is the tolerance; a lost
    # power of `v`, a wrong factor, or a dropped logarithm would be wrong by a factor of
    # order one.  The term at the power 1 of `1/c` stays absent.
    using .ToyFormulas: Orbit, at
    using PostNewtonian: expansion, NoTerm
    using DoubleFloats: Double64

    pn = at(1//0)
    for T ∈ (Float32, Float64, Double64, BigFloat), speed ∈ (1//10, 23//100, 2//5)
        m, v = T(6//10), T(speed)
        binary = Binary(Orbit(m, T(4//10), v))
        ϵ = 8eps(T)
        exact = first_by_hand(m, v)
        for q ∈ (Known.E′, Known.series_of_E′)
            series = expansion(q, binary, pn)
            @test all(isapprox.(present(series), exact; rtol=ϵ))
            @test series.coefficients[2] isa NoTerm
            @test q(binary, pn) ≈ sum(exact) rtol = ϵ
            @test q(binary, pn) isa T
        end
    end
end

@testitem "A derivative keeps the orders and the power of its quantity" setup = [
    ToyFormulas, KnownDerivatives
] begin
    # A derivative is truncated at the order of its quantity, by the same name, and it is
    # complete through the same order, because differentiating each term does not move it to
    # another order.  It also stands for the same power of `1/c`, because `v` is counted as
    # `v/c` and differentiating by it leaves the `1/c` in place, and the derivative of a
    # quantity that does not declare a power, such as `E`, does not declare one either.  The
    # toy energy `Orders.E = 1 + 2x + 3x² + 4x³` names the order `:energy` and is complete
    # through 1PN, so its derivative is `4v + 12v³ + 24v⁵`, truncated to `4v` at 1PN by name
    # or by the rule for incomplete orders; these hold to within `ϵ = 8eps()`.  A derivative
    # is a singleton and a PN expression, and it prints as it is written.  A failure means
    # that a scheme would truncate the derivative of the energy at an order other than that
    # of the energy.
    using .ToyFormulas: Vocabulary, Orders, at, orbit
    using PostNewtonian: order_name, complete_order, c⁻¹exponent, PNExpression
    using PostNewtonian: NoSpins, NoneccentricOrbit, TruncateIncomplete

    binary, v = orbit(), 0.23
    ϵ = 8eps()
    E′ = Derivative(Orders.E, Vocabulary.v)
    @test order_name(E′) === :energy
    @test complete_order(E′, NoSpins, NoneccentricOrbit) === 1
    @test E′(binary, at(1//0)) ≈ 4v + 12v^3 + 24v^5 rtol = ϵ
    @test E′(binary, at((energy=1,))) ≈ 4v rtol = ϵ
    @test E′(binary, at(3; incomplete=TruncateIncomplete())) ≈ 4v rtol = ϵ

    @test c⁻¹exponent(Derivative(Vocabulary.r, Vocabulary.v)) === -2
    @test c⁻¹exponent(Known.E′) === c⁻¹exponent(Known.E) === nothing

    @test E′ === Derivative(Orders.E, Vocabulary.v) && isbits(E′)
    @test E′ isa PNExpression
    @test string(E′) == "Derivative(E, v)"
    @test string(Derivative(Known.E′, Vocabulary.M₁)) == "Derivative(Derivative(E, v), M₁)"
end

@testitem "A definition whose formula is a derivative names the derivative" setup = [
    ToyFormulas, KnownDerivatives
] begin
    # In `@pn_expression F′ = Derivative(E, v)`, the right-hand side cannot be read as a
    # formula, in which `E` and `v` would stand for numbers, so the name is bound to the
    # derivative itself.  This item checks that a definition with an ASCII name and a label
    # binds all three names to that derivative, attaches its docstring to both names, and
    # records the pair of names, and that a target with indices, or `@variable`, is refused
    # with a message.  Each check is exact, so a failure means that a derivative would be
    # declared as a new quantity, or that its docstring or its ASCII name would be lost.
    using .ToyFormulas: Vocabulary
    using PostNewtonian: @formulas, ascii_name, unicode_name

    @formulas module Named
    import ..Known: E
    import ..ToyFormulas.Vocabulary: v
    import PostNewtonian: Derivative
    iscompatible(binary, approximation) = true
    """
        F′(binary, approximation)

    The derivative of `E` with respect to `v`.
    """
    @pn_expression eq = "7" F′, F_deriv = Derivative(E, v)
    end

    derivative = Derivative(Known.E, Vocabulary.v)
    @test Named.F′ === Named.F_deriv === Named.Eq_7 === derivative
    @test Known.E′ === derivative
    @test ascii_name(:F′) === :F_deriv
    @test unicode_name(:F_deriv) === :F′
    # `Base.Docs.doc` has methods only once REPL is loaded, so the module's record is read.
    docstrings = Base.Docs.meta(Named)
    for name ∈ (:F′, :F_deriv)
        text = docstrings[Base.Docs.Binding(Named, name)].docs[Union{}].text[1]
        @test occursin("The derivative of `E` with respect to `v`.", text)
    end

    with_indices = :(@pn_expression G[ℓ, m] = Derivative(E, v))
    as_variable = :(@variable G = Derivative(E, v))
    @test_throws "Got `G[ℓ, m]`." macroexpand(Named, with_indices)
    @test_throws "so `@variable` cannot name it." macroexpand(Named, as_variable)
end

@testitem "A derivative needs a variable that the state stores" setup = [
    ToyFormulas, KnownDerivatives
] begin
    # A derivative is taken with respect to a variable that the state stores, with the other
    # stored numbers held fixed, and a variable that the state computes, such as `x`, would
    # need the others to be held fixed in some other way.  So it is an error, with a message
    # that names the derivative and the state, and so is `v` of another vocabulary than the
    # one the state stores.  A derivative of a variable is not written yet, so making one is
    # an error too.  A failure means that a derivative would return a value that is not
    # defined anywhere.
    using .ToyFormulas: Vocabulary, at, orbit
    using PostNewtonian: PostNewtonian

    binary, pn = orbit(), at(1//0)
    message = "this state does not store that\nvariable"
    @test_throws message Derivative(Known.E, Vocabulary.x)(binary, pn)
    @test_throws "Derivative: `Derivative(E, x)`" Derivative(Known.E, Vocabulary.x)(
        binary, pn
    )
    @test_throws message Derivative(Known.E, PostNewtonian.v)(binary, pn)
    @test_throws MethodError Derivative(Vocabulary.ν, Vocabulary.v)
end

@testitem "Derivatives nest with each other and with a caller's own" setup = [
    ToyFormulas, KnownDerivatives, Allocations
] begin
    # A derivative of a derivative is the second derivative, and a derivative inside a
    # computation that the caller differentiates with ForwardDiff is differentiated in turn.
    # This item compares the second derivative by `v`, taken both ways, with the one written
    # out by hand, and the mixed derivative by `v` and by `M₁` with `E′/M₁`, because `E` is
    # in proportion to `M₁`.  Each holds to within `ϵ = 8eps()`, while a derivative that was
    # lost, or taken twice, would be wrong by a factor of order one.  Every number of a
    # binary is seeded at once, so an operation in these formulas never combines dual
    # numbers of two tags, and a tag of the package's own that did not count the depth of
    # nesting, or that ranked below a caller's, would pass this item.  Each derivative is
    # also inferred, and a first derivative does not allocate, as the quantity itself does
    # not.  In some nested derivatives, such as `E″`, the inner derivative is called
    # dynamically on Julia 1.13, which allocates 96 bytes, so their allocations are not
    # checked.
    using .ToyFormulas: Orbit, Vocabulary, at
    using PostNewtonian: expansion
    using ForwardDiff: derivative

    pn = at(1//0)
    ϵ = 8eps()
    m, v = 0.6, 0.23
    binary = Binary(Orbit(m, 0.4, v))
    E″ = Derivative(Known.E′, Vocabulary.v)
    exact = second_by_hand(m, v)
    @test all(isapprox.(present(expansion(E″, binary, pn)), exact; rtol=ϵ))
    @test E″(binary, pn) ≈ sum(exact) rtol = ϵ
    @test derivative(u -> Known.E′(Binary(Orbit(m, 0.4, u)), pn), v) ≈ sum(exact) rtol = ϵ

    by_mass = Derivative(Known.E′, Vocabulary.M₁)
    @test by_mass(binary, pn) ≈ Known.E′(binary, pn) / m rtol = ϵ
    @test derivative(μ -> Known.E′(Binary(Orbit(μ, 0.4, v)), pn), m) ≈
        Known.E′(binary, pn) / m rtol = ϵ
    @test Derivative(Known.E, Vocabulary.M₁)(binary, pn) ≈ Known.E(binary, pn) / m rtol = ϵ

    first_derivatives = (Known.E′, Derivative(Known.E, Vocabulary.M₁))
    for q ∈ (first_derivatives..., E″, by_mass)
        @inferred q(binary, pn)
    end
    for q ∈ first_derivatives
        @test allocations(q, binary, pn) == 0
    end
end
