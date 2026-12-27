@testitem "The everyday approximation starts from the defaults" begin
    # In the approximation for everyday use, `PNApproximation(orders, replacements...)`,
    # whatever the caller leaves out takes the package's default: harmonic coordinates, the
    # spins of conserved norm under the covariant condition, every known term of an order
    # that is only partly known, and the package's replacements, `DEFAULTS`.  It has three
    # methods: one number is the order named `default`, a named tuple is the orders by
    # name, and the method without orders keeps every known term.  Each is compared with
    # the full form of `core/Approximation.jl`, in which every part is written out, and the
    # two must be identical objects, so a part that was changed or dropped would fail.  The
    # orders are checked as they are in the full form.
    using PostNewtonian: PostNewtonian, order
    using PostNewtonian: ConservedNormCovariant, Harmonic, KeepIncomplete

    defaults = PostNewtonian.PNExpressions.DEFAULTS
    function full(orders)
        return PNApproximation(
            orders, Harmonic(), ConservedNormCovariant(), KeepIncomplete(), defaults
        )
    end

    @test PNApproximation(7//2) === full((default=7//2,))
    @test PNApproximation(3.5) === PNApproximation(7//2)
    @test PNApproximation(2) === full((default=2,))
    @test PNApproximation((default=7//2, waveform=3)) === full((default=7//2, waveform=3))
    @test PNApproximation((waveform=3,)) === full((waveform=3,))
    @test PNApproximation() === full((;))
    @test order(PNApproximation(), :default) === 1//0
    @test order(PNApproximation(), :waveform) === 1//0

    @test_throws "`default`" PNApproximation(0.3)
    @test_throws "`waveform`" PNApproximation((default=3, waveform=-1))
end

@testitem "The everyday approximation takes conventions by keyword" begin
    # The conventions in which the numbers of a binary are read, and the rule for an order
    # that is only partly known, are given to the everyday approximation by the keywords
    # `coordinates`, `spin_variables`, and `incomplete`.  This item gives each keyword
    # alone, and all three together, to each of the three methods, and checks that only
    # the part named by the keyword changes and that the others keep their defaults.  The
    # comparisons are exact.  A failure means that a caller who asks for ADM coordinates,
    # say, would get the formulas of harmonic coordinates without an error.
    using PostNewtonian: coordinates, spin_variables, incomplete, orders
    using PostNewtonian: ADM, CanonicalNewtonWigner, ConservedNormCovariant, Harmonic
    using PostNewtonian: KeepIncomplete, TruncateIncomplete, isadm, iscanonicalnewtonwigner

    parts = (
        (coordinates=ADM(),),
        (spin_variables=CanonicalNewtonWigner(),),
        (incomplete=TruncateIncomplete(),),
        (
            coordinates=ADM(),
            spin_variables=CanonicalNewtonWigner(),
            incomplete=TruncateIncomplete(),
        ),
    )
    for given ∈ parts
        expected = merge(
            (
                coordinates=Harmonic(),
                spin_variables=ConservedNormCovariant(),
                incomplete=KeepIncomplete(),
            ),
            given,
        )
        for (approximation, named) ∈ (
            (PNApproximation(3; given...), (default=3//1,)),
            (
                PNApproximation((default=3, waveform=2); given...),
                (default=3//1, waveform=2//1),
            ),
            (PNApproximation(; given...), (;)),
        )
            @test coordinates(approximation) === expected.coordinates
            @test spin_variables(approximation) === expected.spin_variables
            @test incomplete(approximation) === expected.incomplete
            @test orders(approximation) === named
        end
    end
    @test isadm(PNApproximation(3; coordinates=ADM()))
    @test iscanonicalnewtonwigner(PNApproximation(; spin_variables=CanonicalNewtonWigner()))
end

@testitem "A caller's replacement takes the place of a default" setup = [VocabularySamples] begin
    # A replacement is a pair that gives a quantity a value, as in `r₀′ => 2` for the gauge
    # constant `r₀′`.  In the everyday approximation, the caller's replacements are kept,
    # in the order given, followed by each of the package's defaults, `DEFAULTS`, whose
    # quantity the caller did not replace, so the default for a quantity that the caller
    # replaces is removed and the other defaults are kept.  The package does not have any
    # defaults yet, so the loop over them below is empty until the first one is written.
    # The orders may be left out, as in `PNApproximation(r₀′ => 2)`, which keeps every
    # known term.  The values of the replaced quantities are compared exactly, after
    # conversion to the number type of the binary.  A failure means that an approximation
    # would have two values for one quantity, or would lose a default that the caller did
    # not replace.
    using PostNewtonian: PostNewtonian, orders, replacements, r₀′, ν

    defaults = PostNewtonian.PNExpressions.DEFAULTS
    binary = sample()
    for approximation ∈ (
        PNApproximation(3, r₀′ => 2, ν => 1//5),
        PNApproximation((default=3,), r₀′ => 2, ν => 1//5),
        PNApproximation((;), r₀′ => 2, ν => 1//5),
        PNApproximation(r₀′ => 2, ν => 1//5),
    )
        @test replacements(approximation) === (r₀′ => 2, ν => 1//5, defaults...)
        @test r₀′(binary, approximation) === 2.0
        @test ν(binary, approximation) === 0.2
    end
    @test replacements(PNApproximation()) === defaults
    @test orders(PNApproximation(r₀′ => 2)) === orders(PNApproximation())

    for (quantity, value) ∈ defaults
        approximation = PNApproximation(3, quantity => 7)
        kept = replacements(approximation)
        @test count(pair -> pair.first === quantity, kept) == 1
        @test first(kept) === (quantity => 7)
        @test length(kept) == length(defaults)
    end
end

@testitem "A replacement whose key is not a quantity is refused" begin
    # The key of a replacement is the quantity itself, such as `r₀′`, and not its name.  A
    # name, as in `:r₀′ => 2` or `"r₀′" => 2`, would never match a quantity, so the
    # replacement would not have any effect and the caller would not know.  Such a pair is
    # refused with an `ArgumentError` by each method of the everyday approximation that
    # takes replacements, and the key that was given is printed in the message.  A failure
    # means that a misspelled replacement would pass silently.
    using PostNewtonian: r₀′

    for key ∈ (:r₀′, "r₀′", 1)
        @test_throws ArgumentError PNApproximation(3, key => 2)
        @test_throws ArgumentError PNApproximation((default=3,), key => 2)
        @test_throws ArgumentError PNApproximation((;), r₀′ => 2, key => 2)
        @test_throws ArgumentError PNApproximation(key => 2)
        @test_throws "Got `$(repr(key))`." PNApproximation(3, key => 2)
    end
end
