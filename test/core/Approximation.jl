@testsnippet Approximations begin
    # The constructor in `core/` sets every part of an approximation.  The tests vary one
    # part at a time, so this fills in the package's defaults for the others.
    using PostNewtonian: ConservedNormCovariant, Harmonic, KeepIncomplete
    function approximation_with(
        orders;
        coordinates=Harmonic(),
        spin_variables=ConservedNormCovariant(),
        incomplete=KeepIncomplete(),
        replacements=(),
    )
        return PNApproximation(
            orders, coordinates, spin_variables, incomplete, replacements
        )
    end
end

@testitem "An order is always stored as a rational" setup = [Approximations] begin
    # A PN order may be written as an integer, as a rational, or as a decimal such as `3.5`,
    # which is how a caller from Python writes it.  The orders are a parameter of the type
    # of an approximation, so two spellings of one order must give the same type, or code
    # would be compiled twice for one approximation.  The comparison is exact: the
    # approximations have to be identical objects.
    using PostNewtonian: orders

    approximation = approximation_with((default=7//2, waveform=3))
    @test orders(approximation) === (default=7//2, waveform=3//1)

    @test approximation_with((default=3.5, waveform=3.0)) === approximation
    @test approximation_with((default=7 / 2, waveform=3//1)) === approximation
    @test approximation_with((default=big(7)//2, waveform=Int8(3))) === approximation

    # Any names are accepted, so that a scheme from outside the package can bring its own,
    # and so is no name at all.
    @test orders(approximation_with((default=2, post_adiabatic=1))) ===
        (default=2//1, post_adiabatic=1//1)
    @test orders(approximation_with((;))) === (;)
end

@testitem "An order is found by its name, then by default, then is infinite" setup = [
    Approximations
] begin
    # `order` answers with the first of three that exists: the order of the name that was
    # asked for, the order named `default`, and the order of every known term, which is the
    # rational `1//0`.  This item asks each of four approximations for a name that it has and
    # for one that it lacks, so that each of the three answers is reached with and without a
    # `default`.  A failure means that a series would be truncated at an order that the
    # caller did not choose.
    using PostNewtonian: order

    both = approximation_with((default=7//2, waveform=3))
    @test order(both, :waveform) === 3//1
    @test order(both, :default) === 7//2
    @test order(both, :anything_else) === 7//2

    only_default = approximation_with((default=2,))
    @test order(only_default, :waveform) === 2//1
    @test order(only_default, :default) === 2//1

    only_waveform = approximation_with((waveform=3,))
    @test order(only_waveform, :waveform) === 3//1
    @test order(only_waveform, :default) === 1//0
    @test order(only_waveform, :anything_else) === 1//0

    nothing_named = approximation_with((;))
    @test order(nothing_named, :waveform) === 1//0
    @test order(nothing_named, :default) === 1//0
end

@testitem "A quantity is truncated at the order that it names" setup = [Approximations] begin
    # The order of a quantity is the order of the name that `order_name` gives for it, and
    # that name is `:default` unless the quantity declares another.  No quantity of the
    # package exists yet, so two functions stand in for them here: one declares the name
    # `:waveform`, as the modes of the strain will, and the other declares nothing.
    using PostNewtonian: PostNewtonian, order, order_name

    struct Mode <: Function end
    struct Flux <: Function end
    PostNewtonian.order_name(::Mode) = :waveform
    mode, flux = Mode(), Flux()

    @test order_name(mode) === :waveform
    @test order_name(flux) === :default
    @test order_name(sin) === :default

    both = approximation_with((default=7//2, waveform=3))
    @test order(both, mode) === 3//1
    @test order(both, flux) === 7//2

    # A quantity whose name the approximation lacks falls back as any name does.
    @test order(approximation_with((default=2,)), mode) === 2//1
    @test order(approximation_with((;)), mode) === 1//0
end

@testitem "Every known term is given by infinite order" setup = [Approximations] begin
    # Most often every known term is wanted, and `Inf` is the order that asks for them.  It
    # is stored as the rational `1//0`, which compares greater than every finite order, so
    # the rule "drop the terms beyond the order" needs no special case for it.  It is also
    # what an approximation answers for an order that it does not name.
    using PostNewtonian: order

    every_term = approximation_with((default=Inf,))
    @test order(every_term, :default) === 1//0
    @test isinf(order(every_term, :default))
    @test order(every_term, :default) > typemax(Int)
    @test approximation_with((default=1//0,)) === every_term
    @test order(approximation_with((;)), :default) === order(every_term, :default)
end

@testitem "A number that is not a PN order is rejected" setup = [Approximations] begin
    # A PN order counts powers of `1/c` in pairs, so it is a multiple of one half, and the
    # series start at order zero.  Anything else is a mistake by the caller, and it is an
    # error here, where the approximation is made, instead of a series truncated at an
    # order that nobody meant.  The message names the order that is wrong.
    using PostNewtonian: order

    for bad ∈ (0.3, 1//3, 3.4999, -1, -1//2, -Inf, NaN, 1e20, big(2)^70)
        @test_throws ArgumentError approximation_with((default=bad,))
        @test_throws "`waveform`" approximation_with((default=3, waveform=bad))
    end

    # `typemax(Int)` is the present package's way of asking for every term.  It is a finite
    # order that no series reaches, so it is accepted, and it means the same.
    @test order(approximation_with((default=typemax(Int),)), :default) == typemax(Int)
end

@testitem "Order and convention cost nothing to read" setup = [Approximations] begin
    # The order of a quantity is asked for in the innermost loops of the package, and a
    # formula module checks the conventions in front of every formula.  Both may cost
    # nothing when the code runs only if the compiler can work each out from the types of
    # the arguments.  Each is put into a type here, `Val`, and Julia is asked whether it can
    # infer that type.  The orders are asked for by a literal name, by a quantity, and for
    # each of a tuple of quantities, and of an approximation that has the name, one that has
    # only a default, and one that names nothing.  A failure means that truncation, or a
    # check of the conventions, has become work that is done when the code runs.
    using PostNewtonian: PostNewtonian, order, coordinates, spin_variables
    using PostNewtonian: ADM, CanonicalNewtonWigner, ConservedNormCovariant, Harmonic

    struct Mode <: Function end
    struct Flux <: Function end
    PostNewtonian.order_name(::Mode) = :waveform
    mode, flux = Mode(), Flux()

    by_name(approximation) = Val(order(approximation, :waveform))
    by_quantity(approximation, q) = Val(order(approximation, q))
    for_each(approximation, qs) = map(q -> Val(order(approximation, q)), qs)

    both = approximation_with((default=7//2, waveform=3))
    @test (@inferred by_name(both)) === Val(3//1)
    @test (@inferred by_quantity(both, mode)) === Val(3//1)
    @test (@inferred by_quantity(both, flux)) === Val(7//2)
    @test (@inferred for_each(both, (mode, flux))) === (Val(3//1), Val(7//2))

    only_default = approximation_with((default=2,))
    @test (@inferred by_name(only_default)) === Val(2//1)
    @test (@inferred by_quantity(only_default, mode)) === Val(2//1)

    nothing_named = approximation_with((;))
    @test (@inferred by_name(nothing_named)) === Val(1//0)
    @test (@inferred for_each(nothing_named, (mode, flux))) === (Val(1//0), Val(1//0))

    @test coordinates(both) === Harmonic()
    @test spin_variables(both) === ConservedNormCovariant()

    other = approximation_with(
        (default=7//2,); coordinates=ADM(), spin_variables=CanonicalNewtonWigner()
    )
    @test coordinates(other) === ADM()
    @test spin_variables(other) === CanonicalNewtonWigner()
    @test typeof(other) != typeof(approximation_with((default=7//2,)))

    harmonic_is_settled(approximation) = Val(coordinates(approximation) isa Harmonic)
    covariant_is_settled(approximation) =
        Val(spin_variables(approximation) isa ConservedNormCovariant)
    @test (@inferred harmonic_is_settled(both)) === Val(true)
    @test (@inferred harmonic_is_settled(other)) === Val(false)
    @test (@inferred covariant_is_settled(other)) === Val(false)
end

@testitem "An approximation keeps its rule and its replacements" setup = [Approximations] begin
    # The rule for incomplete orders and the replacements are stored as they are given.  The
    # replacements here are pairs of plain numbers, because no quantity exists yet to be
    # replaced; the test of what a replacement does belongs with the quantities.
    using PostNewtonian: KeepIncomplete, TruncateIncomplete
    default = approximation_with((default=4,))
    @test default.incomplete === KeepIncomplete()
    @test default.replacements === ()

    chosen = approximation_with(
        (default=4,); incomplete=TruncateIncomplete(), replacements=(1 => 2.5, 2 => -239)
    )
    @test chosen.incomplete === TruncateIncomplete()
    @test chosen.replacements === (1 => 2.5, 2 => -239)
    @test isbits(chosen)
end

@testitem "An approximation can be read part by part, and set to one order" setup = [
    Approximations
] begin
    # The machinery reads an approximation through functions, so that an approximation
    # from outside the package can supply the same parts, and it sets one to a single order
    # with `atorder` when it enters an expansion.  This item checks that `incomplete` and
    # `replacements` return what was given, and that `atorder` changes the orders and
    # nothing else: every name that had an order of its own has been dropped, so every
    # quantity is then truncated at the one order.  The comparisons are exact.  The last
    # two tests show that the result has a concrete type that the compiler can infer, when
    # the order is taken from the approximation itself, as the machinery takes it; a failure
    # there would make every formula with an expansion slow.
    using PostNewtonian: incomplete, replacements, atorder, orders, order, coordinates
    using PostNewtonian: spin_variables
    using PostNewtonian: ADM, CanonicalNewtonWigner, KeepIncomplete, TruncateIncomplete

    given = approximation_with(
        (default=3, waveform=7//2);
        coordinates=ADM(),
        spin_variables=CanonicalNewtonWigner(),
        incomplete=TruncateIncomplete(),
        replacements=(1 => 2.5,),
    )
    @test incomplete(given) === TruncateIncomplete()
    @test replacements(given) === (1 => 2.5,)
    @test incomplete(approximation_with((default=4,))) === KeepIncomplete()
    @test replacements(approximation_with((default=4,))) === ()

    set = atorder(given, Val(2//1))
    @test orders(set) === (default=2//1,)
    @test order(set, :waveform) === 2//1
    @test coordinates(set) === ADM()
    @test spin_variables(set) === CanonicalNewtonWigner()
    @test incomplete(set) === TruncateIncomplete()
    @test replacements(set) === (1 => 2.5,)
    @test orders(atorder(given, Val(1//0))) === (default=1//0,)

    at_its_own(approximation) = atorder(approximation, Val(order(approximation, :waveform)))
    @test (@inferred at_its_own(given)) === atorder(given, Val(7//2))
    @test isconcretetype(typeof(set))
end

@testitem "Each predicate of a convention answers from the type alone" setup = [
    Approximations
] begin
    # The conventions of the formulas of a formula module are named in its domain by four
    # predicates of the approximation, `isharmonic`, `isadm`, `isconservednormcovariant`,
    # and `iscanonicalnewtonwigner`, never by `isa` itself.  This item makes an
    # approximation with each pair of conventions and checks that each predicate is true
    # for its own convention and false for the other, and that its answer, put into a type
    # with `Val`, is inferred from the type of the approximation.  With a wrong answer, a
    # paper's formulas would be applied in conventions that it does not use, and with an
    # answer that is not inferred, the check of the domain in front of every formula would
    # cost time when the code runs.  The predicates are public but not exported, because
    # every formula module imports them when it is made, inside the package or outside it.
    using PostNewtonian: ADM, CanonicalNewtonWigner, ConservedNormCovariant, Harmonic
    using PostNewtonian:
        isadm, iscanonicalnewtonwigner, isconservednormcovariant, isharmonic
    predicates = (isharmonic, isadm, isconservednormcovariant, iscanonicalnewtonwigner)
    answers = [
        (Harmonic(), ConservedNormCovariant()) => (true, false, true, false),
        (Harmonic(), CanonicalNewtonWigner()) => (true, false, false, true),
        (ADM(), ConservedNormCovariant()) => (false, true, true, false),
        (ADM(), CanonicalNewtonWigner()) => (false, true, false, true),
    ]
    settled(predicate, approximation) = Val(predicate(approximation))
    for ((coordinates, spin_variables), expected) ∈ answers
        approximation = approximation_with((default=2,); coordinates, spin_variables)
        for (predicate, answer) ∈ zip(predicates, expected)
            @test (@inferred settled(predicate, approximation)) === Val(answer)
        end
    end
    @test all(predicate -> Base.ispublic(PostNewtonian, nameof(predicate)), predicates)
    @test !any(predicate -> Base.isexported(PostNewtonian, nameof(predicate)), predicates)
end
