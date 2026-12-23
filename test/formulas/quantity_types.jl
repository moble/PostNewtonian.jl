@testmodule ToyFormulas begin
    # Two state types, a vocabulary, and the modules of invented papers, for the tests of
    # `formulas/`, which is written before the package has a vocabulary of its own.  The
    # formulas are short enough to evaluate by hand, and the comment of each test item names
    # those that it uses.  The masses are in units of the total mass, and `v` is the speed
    # over `c`.
    using PostNewtonian
    using PostNewtonian: PostNewtonian, @formulas, BinaryState, BinaryParameters
    using PostNewtonian:
        NoSpins, NoneccentricOrbit, ConservedNormCovariant, Harmonic, KeepIncomplete

    # A state that stores the two masses and the speed.
    struct Orbit{T} <: BinaryState{3,T}
        M₁::T
        M₂::T
        v::T
    end

    # A state that stores the separation as well.
    struct Separated{T} <: BinaryState{4,T}
        M₁::T
        M₂::T
        v::T
        r::T
    end

    const States = Union{Orbit,Separated}
    PostNewtonian.spin_trait(::Type{<:States}) = NoSpins
    PostNewtonian.orbit_trait(::Type{<:States}) = NoneccentricOrbit
    function PostNewtonian.swapped(binary::Binary{<:Orbit})
        state = binary.state
        return Binary(Orbit(state.M₂, state.M₁, state.v), binary.parameters)
    end

    # Parameters that store one number, which the vocabulary calls `Λ`.
    struct Tides{T} <: BinaryParameters
        Λ::T
    end

    # The formatter is turned off for the modules, as it is for the papers' modules in
    # `src/references`, so that a formula looks like the printed one.
    #! format: off
    @formulas module Vocabulary
    iscompatible(binary, approximation) = true
    @variable c::PNExpansionVariable{-1} = 1
    @variable G = 1
    @variable M₁, M1
    @variable M₂
    "The total mass."
    @variable M, total_mass = M₁ + M₂
    @variable ν = M₁ * M₂ / M^2
    @variable δ = (M₁ - M₂) / M
    @variable v::PNExpansionVariable{1}
    @variable x::PNExpansionVariable{2} = v^2
    @pn_expression r
    c⁻¹exponent(::typeof(r)) = -2
    @variable a₆
    @variable Λ
    end
    PostNewtonian.vocabulary(::Type{<:States}) = Vocabulary

    # A paper with a flux, an energy that leaves one coefficient open, and a separation.
    # The flux is the first three terms of Eq. (483) of Blanchet (2024), which section 3.5
    # of the plan follows from the printed equation to a number.
    @formulas module Paper
    import ..Vocabulary: c, G, M, ν, v, x, r, a₆
    function iscompatible(binary, approximation)
        return isnoneccentric(binary) && coordinates(approximation) isa Harmonic
    end

    @pn_expression eq="483" ℱ =
        32c^5 / 5G * ν^2 * x^5 * @pn_expansion(1 + (-1247/336 - 35/12 * ν)x + 4π * x^(3/2))
    @pn_expression E =
        -ν * x / 2 * @pn_expansion(
            1 + (-3/4 - 1/12 * ν)x + (-27/8 + 19/8 * ν - 1/24 * ν^2)x^2 + a₆ * x^3
        )
    @pn_expression r = M / x * @pn_expansion(1 + (-1 + ν/3)x)

    # Expressions that show what is counted inside an expansion.
    @pn_expression with_c = @pn_expansion(1 + c^2 * x + x)
    @pn_expression kept = @pn_expansion(1 + c^2 * x^2)
    @pn_expression potential = @pn_expansion(1 + M / r)
    @pn_expression logarithm = @pn_expansion(1 + x * ln(r(binary, approximation)))
    @pn_expression uncounted = @pn_expansion(1 + ν)
    @pn_expression nothing_here = 0
    @pn_expression counted_zero = @pn_expansion(nothing_here)

    # Series with the logarithm of a counted name, which stays in its term's coefficient.
    @pn_expression log_at_3PN = @pn_expansion(1 + 2x + (3 + 4 * ln(16x))x^3)
    @pn_expression log_at_4PN = @pn_expansion(1 + x^4 * ln(x))

    # Expressions that are, and are not, linear in their expansions.
    @pn_expression affine = 3 + 2 * @pn_expansion(1 + x)
    @pn_expression difference = @pn_expansion(1 + x) - 2 * @pn_expansion(x + x^2) / 4
    @pn_expression ratio = 1 / @pn_expansion(1 + x)
    @pn_expression outer = E
    end

    # A paper whose `v` is a speed without a power of `1/c`, defined as the paper does.
    @formulas module OwnSpeed
    iscompatible(binary, approximation) = true
    @variable v = 2
    end

    # A flux and an energy that name orders of their own, and expressions made from them.
    @formulas module Orders
    import ..Vocabulary: x
    iscompatible(binary, approximation) = true
    @pn_expression ℱ = @pn_expansion(1 + x + x^2 + x^3)
    @order_name ℱ = :flux
    @pn_expression E = @pn_expansion(1 + 2x + 3x^2 + 4x^3)
    @order_name E = :energy
    complete_order(::typeof(E), ::Type, ::Type) = 1
    @pn_expression ratio_of_values = ℱ / E
    @pn_expression ratio_of_series = @pn_expansion(ℱ / E)
    @pn_expression factor_outside = E * @pn_expansion(ℱ)
    @pn_expression nested = @pn_expansion(factor_outside)
    @pn_expression called = @pn_expansion(x * E(binary, approximation) + ℱ)
    end

    # A family of modes: two that the paper prints, one that is a plain number, one whose
    # imaginary part begins above its leading term, and the rule for every other, which
    # gives negative `m` from positive `m`, and zero.
    @formulas module Modes
    import ..Vocabulary: ν, δ, x
    iscompatible(binary, approximation) = true
    @pn_expression eq="2" H[2, 2] = @pn_expansion(1 + (-107/42 + 55/42 * ν)x + 2π * x^(3/2))
    @pn_expression eq="3" H[2, 1] =
        im/3 * δ * @pn_expansion(x^(1/2) + (-17/28 + 5/7 * ν)x^(3/2))
    @pn_expression H[2, 0] = -5/(14√6)
    @pn_expression H[3, 3] = @pn_expansion(x^(1/2) + 3im * ν * x^3)
    @pn_expression H[ℓ, m] = m < 0 ? @pn_expansion((-1)^ℓ * conj(H[ℓ, -m])) : 0
    @order_name H = :waveform
    @pn_expression total = @pn_expansion(H[2, 2] + H[2, 1] + H[2, 0] + H[2, -1] + H[3, 1])
    end

    # Formulas whose values are vectors.
    @formulas module Vectors
    import ..Vocabulary: ν, v, x
    import StaticArrays: SVector
    iscompatible(binary, approximation) = true
    @variable n̂ = SVector(1, 0, 0)
    @variable λ̂ = SVector(0, 1, 0)
    @pn_expression P⃗ = ν * @pn_expansion(v * n̂ + x * (n̂ × λ̂))
    @pn_expression in_front = @pn_expansion(1 + x) * n̂
    @pn_expression projected = @pn_expansion((v * n̂ + x * λ̂) ⋅ (n̂ + v * λ̂))
    end
    #! format: on

    # An approximation with the package's defaults for everything but what is given.  One
    # number is the order named `default`.
    function at(
        orders; coordinates=Harmonic(), incomplete=KeepIncomplete(), replacements=()
    )
        named = orders isa NamedTuple ? orders : (default=orders,)
        return PNApproximation(
            named, coordinates, ConservedNormCovariant(), incomplete, replacements
        )
    end

    # The binary of section 3.5 of the plan, in the number type `T`.
    orbit(T=Float64) = Binary(Orbit(T(6) / 10, T(4) / 10, T(23) / 100))
end

@testitem "The value of a quantity is stored, or replaced, or given by its formula" setup = [
    ToyFormulas
] begin
    # The docstring of `Quantity` gives the rule for the value of a quantity in five
    # steps, and this item takes them in order: a field of the state, a field of the
    # parameters, a replacement in the approximation, the formula, and
    # `MissingVariable`.  Every comparison is exact.  A stored value is returned as it is,
    # and each formula here is compared with the same operations done by hand in the same
    # order.  A failure means that a step of the rule was skipped or taken out of turn,
    # which would give a quantity a value from the wrong source.
    using .ToyFormulas: Orbit, Separated, Tides, Vocabulary, Paper, at, orbit
    using .Vocabulary: G, M₁, M, ν, δ, v, r, a₆, Λ
    using PostNewtonian: MissingVariable, Variable

    binary = orbit()
    pn = at(3)

    # The state stores it, or the parameters do.
    @test v(binary, pn) === 0.23
    @test M₁(binary, pn) === 0.6
    @test Λ(Binary(binary.state, Tides(7.5)), pn) === 7.5

    # The approximation replaces it, by a number or by another quantity.  The number takes
    # the number type of the binary.
    @test a₆(binary, at(3; replacements=(a₆ => -239,))) === -239.0
    @test a₆(binary, at(3; replacements=(a₆ => ν,))) === ν(binary, pn)
    @test ν(binary, at(3; replacements=(ν => 0.2, a₆ => 1))) === 0.2
    @test δ(binary, at(3; replacements=(ν => 0.2,))) === δ(binary, pn)

    # A replacement is for the one quantity that it names, whatever the type of the pair.
    loose = (Pair{Variable,Int}(a₆, -239),)
    @test a₆(binary, at(3; replacements=loose)) === -239.0
    @test ν(binary, at(3; replacements=loose)) === ν(binary, pn)

    # Its formula gives it.  An exact result takes the number type of the binary.
    @test M(binary, pn) === 0.6 + 0.4
    @test ν(binary, pn) === 0.6 * 0.4 / (0.6 + 0.4)^2
    @test G(binary, pn) === 1.0
    @test G(orbit(BigFloat), pn) isa BigFloat

    # A stored value takes precedence over the formula: the paper gives `r` as a series,
    # and a state that stores `r` is not asked for it.
    separated = Binary(Separated(0.6, 0.4, 0.23, 20.0))
    @test r(separated, pn) === 20.0
    @test r(binary, pn) ≈ (1 + (-1 + 0.24 / 3) * 0.23^2) / 0.23^2 rtol = 4eps()

    # Nothing gives it.  The error names the quantity and the type of the binary.
    @test_throws MissingVariable a₆(binary, pn)
    @test_throws MissingVariable Λ(binary, pn)
    message = try
        Paper.E(binary, pn)
    catch e
        sprint(showerror, e)
    end
    @test occursin("`a₆`", message) && occursin("Orbit{Float64}", message)

    # A quantity that the binary stores cannot also be replaced, and a variable cannot be
    # replaced by a PN expression, whose value would depend on an order.
    @test_throws "The binary stores `v`" v(binary, at(3; replacements=(v => 0.5,)))
    @test_throws "the variable `a₆` by the PN\nexpression `E`" a₆(
        binary, at(3; replacements=(a₆ => Paper.E,))
    )
end

@testitem "A field stores the vocabulary's quantity and no other of that name" setup = [
    ToyFormulas, ToyStates
] begin
    # A paper may use a name of the vocabulary for a quantity that it defines differently,
    # so a field of a state stores only the quantity of that name in the vocabulary of the
    # state type.  `OwnSpeed.v` has the name of the field `v` and the value 2, and it must
    # not be read from the field.  A state type that does not declare a vocabulary has the
    # package's, `PNVariables`, so the `v` of the toy vocabulary is not stored by it either.
    # The comparisons are exact.  A failure here would give a paper's quantity the value of
    # a different quantity without an error.
    using .ToyFormulas: Vocabulary, OwnSpeed, at, orbit
    using PostNewtonian: PostNewtonian, vocabulary, MissingVariable

    binary = orbit()
    @test Vocabulary.v(binary, at(3)) === 0.23
    @test OwnSpeed.v(binary, at(3)) === 2.0

    @test vocabulary(binary) === Vocabulary
    @test vocabulary(typeof(binary)) === Vocabulary
    @test vocabulary(typeof(binary.state)) === Vocabulary

    undeclared = Binary(ToyStates.Undeclared(0.25, 1.5))
    @test vocabulary(undeclared) === PostNewtonian.PNVariables
    @test_throws MissingVariable Vocabulary.v(undeclared, at(3))
end

@testitem "`stored_quantities` names the quantity of each field of a state" setup = [
    ToyFormulas
] begin
    # `stored_quantities(S)` gives the quantity that each field of the state type `S`
    # stores, in the order of the fields: the quantity of the state's vocabulary whose
    # first name is the name of the field, or `nothing`.  This item checks it exactly for
    # `Quasicircular`, whose vocabulary is the package's, for the toy state `Orbit`, whose
    # vocabulary is a toy one, and for a state of its own with a field `Phi`, the ASCII
    # spelling of `Φ`, which formulas cannot read.  It also checks that the result is
    # inferred, as a tuple of singletons, so that a constructor that calls each quantity
    # does not dispatch at run time.  A failure means that a state would be built from,
    # or checked against, the wrong quantities.
    using PostNewtonian: PostNewtonian, stored_quantities, BinaryState
    using PostNewtonian: M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ
    using .ToyFormulas: Orbit, Vocabulary
    using Test: @inferred

    struct Spelled{T} <: BinaryState{2,T}
        M₁::T
        Phi::T
    end

    @test stored_quantities(Quasicircular) === (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)
    @test (@inferred stored_quantities(Quasicircular{Float64})) === (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)
    @test stored_quantities(Orbit) === (Vocabulary.M₁, Vocabulary.M₂, Vocabulary.v)
    @test (@inferred stored_quantities(Spelled{Float64})) === (M₁, nothing)
end

@testitem "A quantity is called without an approximation if it does not need one" setup = [
    ToyFormulas
] begin
    # `q(binary)` gives the value of a quantity that the binary stores or that a formula
    # gives from such quantities, and anything that needs an approximation raises
    # `MissingApproximation`, because the package does not assume one.  The message has to
    # name the quantity that was called, and not the one deep inside its formula that asked
    # for an order.  A state by itself is called as a binary without parameters.  The
    # comparisons are exact.
    using .ToyFormulas: Separated, Vocabulary, Paper, Modes, at, orbit
    using .Vocabulary: ν, x, r, a₆
    using PostNewtonian: MissingApproximation

    binary = orbit()
    @test ν(binary) === ν(binary, at(3))
    @test x(binary) === 0.23^2
    @test ν(binary.state) === ν(binary)
    @test ν(binary.state, at(3)) === ν(binary)

    # A PN expression does not need an approximation when the binary stores it, or when its
    # formula does not use anything from one, as in the mode that is a plain number.
    @test r(Binary(Separated(0.6, 0.4, 0.23, 20.0))) === 20.0
    @test Modes.H[2, 0](binary) === Modes.H[2, 0](binary, at(1)) === -5 / (14 * sqrt(6))

    # A series needs an order, and a variable without a formula may be supplied by an
    # approximation.  `outer` is defined as `E`, and the message names `outer`.
    @test_throws MissingApproximation Paper.E(binary)
    @test_throws MissingApproximation a₆(binary)
    @test_throws "`outer` needs an approximation" Paper.outer(binary)

    # A domain that names a convention needs an approximation to read it from, so a plain
    # number of such a paper needs one as well.
    @test_throws "`nothing_here` needs an approximation" Paper.nothing_here(binary)
end

@testitem "The terms of an expansion are counted by the powers that quantities declare" setup = [
    ToyFormulas
] begin
    # Inside `@pn_expansion`, `x` is counted as `x/c^2` and `v` as `v/c`, and the series is
    # truncated at the order of the approximation, relative to the factor in front.  This
    # item follows section 3.5 of the plan: the flux `ℱ` is typed as its paper prints it,
    # and its series and its values at four orders are compared with the three terms
    # evaluated by hand.  The by-hand numbers use `v^3` for `x^(3/2)`.  The tolerance is a
    # few rounding errors, and a term at the wrong power, or one that is kept or dropped
    # wrongly, changes the result in its second digit.
    #
    # The rest checks one rule of section 3.4 each: that `c` counts, that a term keeps its
    # coefficient beyond the order until it is added to a series, that a PN expression
    # with a declared power is counted by it, that a quantity called as a function inside
    # an expansion is an ordinary number, that an expansion in which nothing is counted is
    # an error, and that a PN expression counts even where it is the plain number 0.
    using .ToyFormulas: Paper, at, orbit
    using PostNewtonian: expansion, NoTerm, PNExpansion

    binary = orbit()
    ν, v = 0.6 * 0.4, 0.23
    x = v^2
    front = 32 / 5 * ν^2 * x^5
    terms = (front, front * (-1247 / 336 - 35 / 12 * ν) * x, front * 4π * v^3)
    ϵ = 8eps()

    series = expansion(Paper.ℱ, binary, at(3//2))
    @test series isa PNExpansion{3//2,Float64}
    @test series.coefficients[2] === NoTerm()
    @test all(isapprox.(series.coefficients[[1, 3, 4]], terms; rtol=ϵ))

    @test Paper.ℱ(binary, at(0)) ≈ terms[1] rtol = ϵ
    @test Paper.ℱ(binary, at(1//2)) ≈ terms[1] rtol = ϵ
    @test Paper.ℱ(binary, at(1)) ≈ terms[1] + terms[2] rtol = ϵ
    @test Paper.ℱ(binary, at(3//2)) ≈ sum(terms) rtol = ϵ
    @test Paper.ℱ(binary, at(4)) === Paper.ℱ(binary, at(3//2))
    @test Paper.ℱ(binary, at(1//0)) === Paper.ℱ(binary, at(3//2))
    @test Paper.Eq_483 === Paper.ℱ

    # `c` has the power -1, so `c^2 * x` has the power 0 and joins the leading term.
    @test expansion(Paper.with_c, binary, at(1)).coefficients === (1 + x, NoTerm(), x)

    # `x^2` is beyond 1PN, and `c^2 * x^2` is not: the coefficient survives the product.
    @test expansion(Paper.kept, binary, at(1)).coefficients === (1.0, NoTerm(), x^2)

    # `r` declares the power -2, so `M / r` has the power 2, with the value of `r` in it.
    r = Paper.r(binary, at(1))
    @test expansion(Paper.potential, binary, at(1)).coefficients === (1.0, NoTerm(), 1 / r)
    @test Paper.potential(binary, at(0)) === 1.0

    # Called as a function, `r` is a number, so its logarithm does not change the power.
    @test expansion(Paper.logarithm, binary, at(1)).coefficients ===
        (1.0, NoTerm(), x * log(r))

    @test_throws "Nothing inside this `@pn_expansion` is counted" Paper.uncounted(
        binary, at(1)
    )
    @test Paper.counted_zero(binary, at(1)) === 0.0
    @test expansion(Paper.counted_zero, binary, at(1)).coefficients === (0.0,)
end

@testitem "The logarithm of a counted quantity is a number in a coefficient" setup = [
    ToyFormulas, Allocations
] begin
    # A paper prints a term such as `x^3 ln(16x)`, in which the logarithm is of a bare name
    # that `@pn_expansion` counts.  By section 3.4 of the plan that logarithm is an
    # ordinary number, the logarithm of the value, so the term has the power of `x^3`.
    # The toy paper has such a series, with its logarithm at 3PN, and the plan's own
    # example, `x^4 * ln(x)`.  Their coefficients are compared exactly with the same
    # arithmetic on plain numbers, at PN orders that keep the term and at one that drops
    # it.  The value on a `BigFloat` is compared with the formula written out in
    # `BigFloat`, within 8 units of its rounding, which a logarithm taken in `Float64`
    # would fail at the twentieth digit.  A call must be inferred and allocate nothing.
    using .ToyFormulas: Paper, at, orbit
    using PostNewtonian: expansion, NoTerm

    binary = orbit()
    v = 0.23
    x = v^2
    N = NoTerm()

    # (3 + 4 ln(16x)) x³ has the power 6 of `1/c`, and is dropped below 3PN.
    third = (3 + 4 * log(16 * x)) * x^3
    @test expansion(Paper.log_at_3PN, binary, at(3)).coefficients ===
        (1.0, N, 2x, N, N, N, third)
    @test expansion(Paper.log_at_3PN, binary, at(5//2)).coefficients === (1.0, N, 2x)
    @test Paper.log_at_3PN(binary, at(5//2)) === 1.0 + 2x
    @test Paper.log_at_3PN(binary, at(3)) === 1.0 + 2x + third

    # x⁴ ln(x) has the power 8, so it appears at 4PN and not at 3.5PN.
    @test expansion(Paper.log_at_4PN, binary, at(7//2)).coefficients === (1.0,)
    @test expansion(Paper.log_at_4PN, binary, at(4)).coefficients ===
        (1.0, N, N, N, N, N, N, N, x^4 * log(x))

    setprecision(BigFloat, 256) do
        ξ = (big(23) / 100)^2
        written_out = 1 + 2ξ + (3 + 4 * log(16 * ξ)) * ξ^3
        @test Paper.log_at_3PN(orbit(BigFloat), at(3)) ≈ written_out rtol = 8eps(BigFloat)
    end
    @test Paper.log_at_3PN(orbit(Float32), at(3)) isa Float32

    for q ∈ (Paper.log_at_3PN, Paper.log_at_4PN), pn ∈ (at(5//2), at(4))
        @inferred q(binary, pn)
        @test allocations(q, binary, pn) == 0
        @inferred expansion(q, binary, pn)
        @test allocations(expansion, q, binary, pn) == 0
    end
end

@testitem "A series is truncated at the order that it names, or at the outer order" setup = [
    ToyFormulas
] begin
    # A quantity names the order at which its series are truncated, and a series that is
    # formed inside another is truncated at the order of the outer one.  The module
    # `Orders` has a flux `1 + x + x² + x³` that names the order `flux`, and an energy
    # `1 + 2x + 3x² + 4x³` that names `energy`.  Under an approximation whose orders are
    # 1PN by default, 3PN for the flux, and 2PN for the energy, this item checks each place
    # where one of them can be named.  The expected numbers are polynomials evaluated by
    # hand at `x = 1/4`, where every term is exact in binary, so most comparisons are
    # exact; a series truncated at the wrong order differs in its first or second digit.
    #
    # The last part sets `TruncateIncomplete`, under which the energy stops at the order 1
    # that it declares complete, wherever it is named.
    using .ToyFormulas: Orbit, Orders, at
    using PostNewtonian: expansion, NoTerm, TruncateIncomplete

    binary = Binary(Orbit(0.6, 0.4, 0.5))
    x = 0.25
    F(n) = sum(x^k for k ∈ 0:n)
    E(n) = sum((k + 1) * x^k for k ∈ 0:n)
    mixed = at((default=1, flux=3, energy=2))

    # By itself, each is truncated at its own order.
    @test Orders.ℱ(binary, mixed) === F(3)
    @test Orders.E(binary, mixed) === E(2)

    # Outside an expansion, each keeps its own order: a ratio of values.
    @test Orders.ratio_of_values(binary, mixed) === F(3) / E(2)
    @test Orders.factor_outside(binary, mixed) === E(2) * F(1)

    # Inside an expansion, both have the order of that expansion, which is the default: the
    # ratio `(1 + x) / (1 + 2x)` is `1 - x` through 1PN.
    @test expansion(Orders.ratio_of_series, binary, mixed).coefficients ===
        (1.0, NoTerm(), -x)

    # An expression named inside an expansion is evaluated at the outer order throughout,
    # including what stands outside its own expansion.
    @test expansion(Orders.nested, binary, mixed).coefficients ===
        (E(1), NoTerm(), E(1) * x)

    # Called as a function with the approximation of the formula, a quantity has the order
    # that it names under that approximation.
    @test Orders.called(binary, mixed) === x * E(2) + F(1)

    # A PN expression that replaces another stands in place of its formula, so its series
    # are truncated at the order of the one that it replaces.  The energy in place of the
    # flux has the flux's order 3, and the series of the flux is then that series.
    replaced = at((default=1, flux=3, energy=2); replacements=(Orders.ℱ => Orders.E,))
    @test Orders.ℱ(binary, replaced) === E(3)
    @test expansion(Orders.ℱ, binary, replaced) === expansion(Orders.E, binary, at(3))

    # Under `TruncateIncomplete`, the energy stops at 1PN, and the flux, which declares no
    # complete order, does not stop.  `(1 + x + x² + x³) / (1 + 2x)` is `1 - x + 3x² - 5x³`.
    complete = at(3; incomplete=TruncateIncomplete())
    @test Orders.E(binary, complete) === E(1)
    @test Orders.ℱ(binary, complete) === F(3)
    @test expansion(Orders.ratio_of_series, binary, complete).coefficients ===
        (1.0, NoTerm(), -x, NoTerm(), 3x^2, NoTerm(), -5x^3)
    @test Orders.E(binary, at(1//2; incomplete=TruncateIncomplete())) === E(0)
end

@testitem "The series of an expression sums to its value, where it has a series" setup = [
    ToyFormulas
] begin
    # `expansion(q, binary, approximation)` is the series whose sum is the value.  It exists
    # where the formula is linear in its expansions: a factor times an expansion, a sum of
    # such products, or one of these plus a number, which joins the term of the power 0.
    # For anything else, such as one over an expansion, the value exists and the series
    # does not, and the error has to state that.  The sums are compared with the values to a
    # few rounding errors, because the factor is multiplied into each term before the sum
    # and into the sum after it.  The coefficients of the two expressions that mix numbers
    # and expansions are compared exactly with the same operations done by hand.
    using .ToyFormulas: Separated, Paper, at, orbit
    using PostNewtonian: expansion, NoTerm, PNExpansion, LinearSeries, PNTerm
    using LinearAlgebra: ⋅, ×
    using StaticArrays: SVector

    binary = orbit()
    x = 0.23^2
    pn = at(3; replacements=(Paper.a₆ => -239,))

    for q ∈ (Paper.ℱ, Paper.E, Paper.r, Paper.affine, Paper.difference, Paper.outer)
        series = expansion(q, binary, pn)
        @test series isa PNExpansion{3//1,Float64}
        @test sum(series) ≈ q(binary, pn) rtol = 8eps()
    end

    @test expansion(Paper.affine, binary, pn).coefficients === (5.0, NoTerm(), 2x)
    @test expansion(Paper.difference, binary, pn).coefficients ===
        (1.0, NoTerm(), x - 2x / 4, NoTerm(), -2x^2 / 4)

    # A plain value is the series of one term: a stored quantity, and a formula without an
    # expansion.
    separated = Binary(Separated(0.6, 0.4, 0.23, 20.0))
    @test expansion(Paper.r, separated, pn).coefficients === (20.0,)
    @test expansion(Paper.nothing_here, binary, pn).coefficients === (0.0,)

    # One over an expansion has a value but does not have a series.
    @test Paper.ratio(binary, pn) ≈ 1 / (1 + x) rtol = 8eps()
    @test_throws "has a value but does not have a series" expansion(Paper.ratio, binary, pn)

    # The operations that keep a series, on the series itself.
    a = LinearSeries(1 + PNTerm{2//1,2}(0.5))
    n̂, λ̂ = SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0)
    @test (-a).series.coefficients === (-1.0, NoTerm(), -0.5)
    @test (+a) === a
    @test conj(LinearSeries(im * a.series)).series.coefficients ===
        (conj(1.0im), NoTerm(), conj(0.5im))
    @test (a + a - a / 2 + 1 - 2 * a).series.coefficients === (0.5, NoTerm(), -0.25)
    @test (2 - a).series.coefficients === (1.0, NoTerm(), -0.5)
    @test (a * n̂).series.coefficients === (n̂, NoTerm(), 0.5n̂)
    @test ((n̂ * a) ⋅ n̂).series.coefficients === (1.0, NoTerm(), 0.5)
    @test (λ̂ × (a * n̂)).series.coefficients === (λ̂ × n̂, NoTerm(), 0.5(λ̂ × n̂))

    # Every other operation is refused with the same message.
    for refused ∈ (() -> a * a, () -> 1 / a, () -> a / a, () -> a^2, () -> inv(a))
        @test_throws "has a value but does not have a series" refused()
    end
    for product ∈ (⋅, ×)
        @test_throws "has a value but does not have a series" product(a * n̂, a * λ̂)
    end
    for f ∈ (sqrt, cbrt, log, exp)
        @test_throws "has a value but does not have a series" f(a)
    end
end

@testitem "A member of a family is the quantity with those indices" setup = [ToyFormulas] begin
    # `H[2, 2]` is a quantity whose type has the indices as parameters, so a formula written
    # for particular indices takes precedence over the one written with general indices.
    # The module `Modes` prints two modes, gives one as a plain number, and gives every
    # other by a rule: a mode with negative `m` is `(-1)^ℓ` times the conjugate of the mode
    # with positive `m`, and the rest are zero.  Each value is compared with its formula
    # evaluated by hand, to a few rounding errors.  So is the conjugate relation, because
    # the rule multiplies the factor in front into each term of the series that it names.
    #
    # The family names the order `waveform`, which every member has unless it names one of
    # its own, and `family` leads from a member back to `H`.  `@order_name` refuses a
    # declaration without a name, with a message.  Under an approximation whose default
    # order is 1PN and whose waveform order is 1.5PN, each mode must keep its 1.5PN term,
    # and the sum `total`, which names the default order, must drop it.
    using .ToyFormulas: Modes, at, orbit
    using .Modes: H
    using PostNewtonian: @formulas, @order_name, expansion, order, order_name, family
    using PostNewtonian: PNExpression, Family, NoTerm

    binary = orbit()
    ν, δ, v = 0.6 * 0.4, 0.6 - 0.4, 0.23
    x = v^2
    pn = at(3)
    ϵ = 8eps()

    H22 = 1 + x * (-107 / 42 + 55 / 42 * ν) + 2π * v^3
    H21 = im / 3 * δ * (v + v^3 * (-17 / 28 + 5ν / 7))
    @test H[2, 2](binary, pn) ≈ H22 rtol = ϵ
    @test H[2, 1](binary, pn) ≈ H21 rtol = ϵ
    @test H[2, 0](binary, pn) ≈ -5 / (14 * sqrt(6)) rtol = ϵ
    @test H[2, -1](binary, pn) ≈ conj(H21) rtol = ϵ
    @test H[2, -2](binary, pn) === H[2, 2](binary, pn)
    @test H[3, -1](binary, pn) === -conj(H[3, 1](binary, pn))
    @test H[3, 1](binary, pn) === 0.0
    @test H[4, 0](binary, pn) === 0.0

    # The rule keeps the series of the mode that it names, with its powers.
    @test expansion(H[2, -1], binary, pn).coefficients[[2, 4]] ==
        conj.(expansion(H[2, 1], binary, pn).coefficients[[2, 4]])

    # What a member and a family are.
    @test H isa Family
    @test H[2, 2] isa eltype(H){2,2}
    @test eltype(H) <: PNExpression
    @test H[2, 2] === Modes.Eq_2
    @test H[Int8(2), 0x01] === H[2, 1]
    @test string(H[2, -1]) == "H[2, -1]" && string(H) == "H"
    @test_throws "`H` has 2 indices.\nGot `H[2, 2, 0]`." H[2, 2, 0]
    @test_throws "`H` has 2 indices.\nGot `H[2]`." H[2]

    # A declaration for the family holds for every member, unless a member declares its own.
    @test order_name(H) === order_name(H[5, -3]) === :waveform
    @test family(H[5, -3]) === H && family(Modes.total) === nothing
    @formulas module MemoryModes
    iscompatible(binary, approximation) = true
    @pn_expression G[ℓ, m] = 0
    @order_name G = :waveform
    @order_name G[2, 0] = :memory
    end
    @test order_name(MemoryModes.G[2, 2]) === :waveform
    @test order_name(MemoryModes.G[2, 0]) === :memory
    @test_throws "Got `@order_name H`." macroexpand(@__MODULE__, :(@order_name H))
    waveform = at((default=1, waveform=3//2))
    @test order(waveform, H[5, -3]) === 3//2
    @test H[2, 2](binary, waveform) ≈ H22 rtol = ϵ
    @test H[2, 2](binary, at(1)) ≈ H22 - 2π * v^3 rtol = ϵ
    total = expansion(Modes.total, binary, waveform)
    @test length(total.coefficients) == 3
    @test sum(total) ≈ H22 - 2π * v^3 - 5 / (14 * sqrt(6)) rtol = ϵ
end

@testitem "A formula may have vectors in it, and a vector in front of it" setup = [
    ToyFormulas
] begin
    # A spin, a unit vector, and a kick are vectors, so the series of a formula may have
    # vectors for coefficients, combined by the dot product and the cross product.  The
    # module `Vectors` has a series of vectors, a scalar series times a vector, which is
    # the form in which Kidder (1995) prints the precession of a spin, and a dot product
    # of two series.  Its unit vectors have whole numbers for components, so every
    # comparison is exact.  A cross product taken in the wrong order would change a sign.
    using .ToyFormulas: Vectors, at, orbit
    using PostNewtonian: expansion, NoTerm
    using StaticArrays: SVector

    binary = orbit()
    ν, v = 0.6 * 0.4, 0.23
    x = v^2
    n̂, λ̂, ẑ = SVector(1, 0, 0), SVector(0, 1, 0), SVector(0, 0, 1)

    # A unit vector written in whole numbers has its value in the binary's number type.
    @test Vectors.n̂(binary) === SVector(1.0, 0.0, 0.0)
    @test expansion(Vectors.P⃗, binary, at(1)).coefficients ===
        (NoTerm(), ν * v * n̂, ν * x * ẑ)
    @test Vectors.P⃗(binary, at(1)) === ν * v * n̂ + ν * x * ẑ
    @test Vectors.P⃗(binary, at(1//2)) === ν * v * n̂

    @test Vectors.in_front(binary, at(1)) === (1 + x) * n̂
    @test expansion(Vectors.in_front, binary, at(1)).coefficients ===
        (1.0n̂, NoTerm(), x * n̂)

    # `(v n̂ + x λ̂) ⋅ (n̂ + v λ̂)` is `v + x v`, with the powers 1 and 3.  The two products
    # at the power 2 vanish because the vectors are orthogonal, which the types do not
    # show, so that term is present and is zero.
    @test expansion(Vectors.projected, binary, at(3//2)).coefficients ===
        (NoTerm(), v, 0.0, x * v)
end

@testitem "The value of a quantity has the same type at every order" setup = [ToyFormulas] begin
    # Code that uses a value is written once for every order, so the type of the value
    # must not depend on the order.  It would if a dropped term took its type with it.
    # The imaginary part of the (2,2) mode begins at 2.5PN, and a precession rate has no
    # term at the lowest order, so the mode would be real below 2.5PN, and the rate would
    # be the number zero where it is a vector at every other order.
    #
    # `Modes.H[3, 3]` is `v + 3i ν x^3`, which is real through 2.5PN.  `Vectors.P⃗` begins
    # at 0.5PN, and `Vectors.projected` is the dot product of two series.  Their values at
    # low orders are compared exactly with a complex number, a zero vector, and a real
    # zero.  Then each PN expression of the toy modules is evaluated at the eight orders
    # from 0 to 3.5, and its type at each must be its type at 3.5PN, where every term is
    # present.  The types are compared with `===`, so any dependence on the order fails.
    using .ToyFormulas: Paper, Orders, Modes, Vectors, at, orbit
    using PostNewtonian: expansion
    using StaticArrays: SVector

    binary = orbit()
    ν, v = 0.6 * 0.4, 0.23
    x = v^2

    @test Modes.H[3, 3](binary, at(0)) === 0.0 + 0.0im
    @test Modes.H[3, 3](binary, at(5//2)) === v + 0.0im
    @test Modes.H[3, 3](binary, at(3)) === v + 3im * ν * x^3
    @test Modes.H[3, -3](binary, at(0)) === 0.0 + 0.0im
    @test Vectors.P⃗(binary, at(0)) === SVector(0.0, 0.0, 0.0)
    @test sum(expansion(Vectors.P⃗, binary, at(0))) === SVector(0.0, 0.0, 0.0)
    @test Vectors.projected(binary, at(0)) === 0.0

    quantities = (
        Paper.ℱ,
        Paper.E,
        Paper.r,
        Paper.logarithm,
        Paper.ratio,
        Orders.ratio_of_series,
        Orders.nested,
        Modes.H[2, 2],
        Modes.H[2, 1],
        Modes.H[2, -1],
        Modes.H[3, 3],
        Modes.H[3, -3],
        Modes.total,
        Vectors.P⃗,
        Vectors.in_front,
        Vectors.projected,
    )
    replacements = (Paper.a₆ => -239,)
    for q ∈ quantities
        type = typeof(q(binary, at(7//2; replacements)))
        for O ∈ 0:(1 // 2):3
            @test typeof(@inferred q(binary, at(O; replacements))) === type
        end
    end
end

@testitem "A formula gives the same number in every number type, and rounds nothing" setup = [
    ToyFormulas, SymbolicNumbers
] begin
    # A formula is typed once and evaluated in whatever number type the binary has.  This
    # item evaluates the flux and the energy of `Paper` in `Float32`, `Float64`, and
    # `BigFloat`, and on the symbolic number of the tests, which records the arithmetic
    # done on it and combines with nothing but whole numbers and irrational constants.  A
    # formula that succeeds on it has therefore brought in no float of its own, and the
    # recorded arithmetic, carried out in `BigFloat`, has to agree with the `BigFloat`
    # result to 70 digits.  The floats have to agree with it to a few of their own rounding
    # errors, so a constant that was rounded to `Float64` on the way would show in the
    # `BigFloat` comparison at the sixteenth digit.
    using .ToyFormulas: Orbit, Paper, at, orbit
    using .SymbolicNumbers: Symbolic, value

    pn = at(3; replacements=(Paper.a₆ => -239,))
    symbols = Binary(Orbit(Symbolic(:M₁), Symbolic(:M₂), Symbolic(:v)))
    numbers = (M₁=big"0.6", M₂=big"0.4", v=big"0.23")

    setprecision(BigFloat, 256) do
        for q ∈ (Paper.ℱ, Paper.E)
            exact = q(orbit(BigFloat), pn)
            recorded = q(symbols, pn)
            @test recorded isa Symbolic
            @test value(recorded, BigFloat, numbers) ≈ exact rtol = 1e-70
            @test q(orbit(Float64), pn) ≈ exact rtol = 16eps(Float64)
            @test q(orbit(Float32), pn) ≈ exact rtol = 16eps(Float32)
            @test q(orbit(Float32), pn) isa Float32
        end
    end
end

@testitem "A dual number passes through a formula with its derivative" setup = [ToyFormulas] begin
    # The rates of a scheme are derivatives of formulas, taken by automatic
    # differentiation, so a dual number has to pass through the machinery as any number
    # does.  The flux of `Paper` is `(32/5) ν² v¹⁰ (1 + a v² + 4π v³)`, whose derivative
    # by `v` is written out by hand here.  The two agree to a few rounding errors; a
    # derivative lost anywhere in the machinery would give zero or a wrong power.
    using .ToyFormulas: Orbit, Paper, at
    using ForwardDiff: derivative

    ν = 0.6 * 0.4
    a = -1247 / 336 - 35 / 12 * ν
    flux(v) = Paper.ℱ(Binary(Orbit(oftype(v, 0.6), oftype(v, 0.4), v)), at(3//2))
    by_hand(v) = 32 / 5 * ν^2 * (10v^9 + 12a * v^11 + 13 * 4π * v^12)

    @test derivative(flux, 0.23) ≈ by_hand(0.23) rtol = 16eps()
    @test derivative(flux, 0.4) ≈ by_hand(0.4) rtol = 16eps()
end

@testitem "Evaluating a quantity is compiled to plain arithmetic" setup = [
    ToyFormulas, Allocations
] begin
    # Everything that the machinery decides, it decides from types: where a value comes
    # from, whether a domain holds, which terms are kept, and which member of a family is
    # meant.  So the compiler can settle all of it, and a call must have a type that it can
    # infer and must allocate nothing.  This item checks both for every quantity of the toy
    # modules, as a value and as a series, including one that is stored, one that is
    # replaced, and one evaluated on a `BigFloat`, where only the inference is checked,
    # because a `BigFloat` allocates.  A failure means that some step has become a dynamic
    # call, which would slow every formula by orders of magnitude.
    using .ToyFormulas: Separated, Vocabulary, Paper, Orders, Modes, Vectors, at, orbit
    using PostNewtonian: expansion, PNExpression, TruncateIncomplete

    binary = orbit()
    pn = at(3; replacements=(Paper.a₆ => -239,))
    mixed = at(
        (default=1, flux=3, energy=2);
        incomplete=TruncateIncomplete(),
        replacements=(Paper.a₆ => -239,),
    )
    quantities = (
        Vocabulary.M,
        Vocabulary.ν,
        Vocabulary.x,
        Vocabulary.a₆,
        Paper.ℱ,
        Paper.E,
        Paper.r,
        Paper.with_c,
        Paper.potential,
        Paper.logarithm,
        Paper.counted_zero,
        Paper.affine,
        Paper.difference,
        Paper.ratio,
        Paper.outer,
        Orders.ℱ,
        Orders.ratio_of_values,
        Orders.ratio_of_series,
        Orders.factor_outside,
        Orders.nested,
        Orders.called,
        Modes.H[2, 2],
        Modes.H[2, 1],
        Modes.H[2, 0],
        Modes.H[2, -1],
        Modes.H[3, -1],
        Modes.total,
        Vectors.n̂,
        Vectors.P⃗,
        Vectors.in_front,
        Vectors.projected,
    )
    for q ∈ quantities, approximation ∈ (pn, mixed)
        @inferred q(binary, approximation)
        @test allocations(q, binary, approximation) == 0
        @inferred q(orbit(BigFloat), approximation)
    end
    for q ∈ quantities
        (q isa PNExpression && q !== Paper.ratio) || continue
        @inferred expansion(q, binary, pn)
        @test allocations(expansion, q, binary, pn) == 0
    end

    separated = Binary(Separated(0.6, 0.4, 0.23, 20.0))
    @inferred Paper.r(separated, pn)
    @inferred Paper.potential(separated, pn)
    @test allocations(Paper.potential, separated, pn) == 0
    @inferred Vocabulary.ν(binary)
    @test allocations(Vocabulary.ν, binary) == 0
end
