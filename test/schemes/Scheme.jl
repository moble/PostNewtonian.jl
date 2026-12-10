@testmodule BrokenSchemes begin
    # Toy schemes for the tests of `check_scheme`.  `Broken{:none}` is TaylorT1 at 0PN under
    # another name, and every other `Broken{fault}` differs from it only in the one fault
    # that its parameter names.  `Bare` is a scheme type without any methods.
    using PostNewtonian: PostNewtonian, Binary, PNApproximation, Scheme, TaylorT1
    using PostNewtonian: tangent, termination, v

    struct Bare <: Scheme end
    struct Broken{fault} <: Scheme end

    const newtonian = TaylorT1(PNApproximation(0))

    # The approximation is a symbol.
    PostNewtonian.approximation(::Broken) = PNApproximation(0)
    PostNewtonian.approximation(::Broken{:approximation}) = :Newtonian

    # The tangent is a tuple, is not finite, is not inferred, or raises an error.
    PostNewtonian.tangent(binary::Binary, ::Broken) = tangent(binary, newtonian)
    function PostNewtonian.tangent(binary::Binary, ::Broken{:layout})
        return Tuple(tangent(binary, newtonian))
    end
    function PostNewtonian.tangent(binary::Binary, ::Broken{:nonfinite})
        return tangent(binary, v => v(binary) / 0)
    end
    function PostNewtonian.tangent(binary::Binary, ::Broken{:uninferred})
        return Base.inferencebarrier(tangent(binary, newtonian))
    end
    function PostNewtonian.tangent(binary::Binary, ::Broken{:tangent_raises})
        throw(DomainError(v(binary), "This toy scheme does not have a tangent."))
    end

    # The termination is a tuple, leaves out the validity, or raises an error.
    function PostNewtonian.termination(binary, rates, ::Broken)
        return termination(binary, rates, newtonian)
    end
    function PostNewtonian.termination(binary, rates, ::Broken{:unnamed})
        return Tuple(termination(binary, rates, newtonian))
    end
    PostNewtonian.termination(_, rates, ::Broken{:invalid}) = (; v̇=v(rates))
    function PostNewtonian.termination(binary, _, ::Broken{:termination_raises})
        throw(DomainError(v(binary), "This toy scheme does not have a termination."))
    end
end

@testitem "Every breach of the contract of a scheme is reported" setup = [
    VocabularySamples, BrokenSchemes
] begin
    # `check_scheme(scheme, samples...)` lists the ways in which a scheme fails the contract
    # of a scheme on sample binaries, and the test item beside the definition of each scheme
    # type checks that the list is empty.  Each toy scheme of `BrokenSchemes` but
    # `Broken{:none}` has one fault, which must be reported once for the scheme, or once for
    # each sample if it lies in the tangent or the termination, and it must be the only
    # problem reported.  `Broken{:none}` must give an empty list, and a call without
    # samples must be reported as one that did not check anything.  Each report is
    # recognized by a phrase of its sentence.  A failure means that a scheme with that
    # fault would pass its test item.
    using PostNewtonian: check_scheme
    using .BrokenSchemes: Bare, Broken

    samples = (sample(), BBH(sample(Float32; M₁=1//2, M₂=1//2, χ₁ˡ=0, χ₂ˡ=0).state))
    @test isempty(check_scheme(Broken{:none}(), samples...))

    in_each_sample = (
        :layout => "has the type",
        :nonfinite => "has numbers that are not finite",
        :uninferred => "cannot infer the type of the tangent",
        :tangent_raises => "The tangent of `Broken` raised `DomainError`",
        :unnamed => "where named numbers are needed",
        :invalid => "does not include the conditions of `validity`",
        :termination_raises => "The termination of `Broken` raised `DomainError`",
    )
    for (fault, phrase) ∈ in_each_sample
        problems = check_scheme(Broken{fault}(), samples...)
        @test length(problems) == length(samples)
        @test all(contains(phrase), problems)
    end

    problems = check_scheme(Broken{:approximation}(), samples...)
    @test length(problems) == 1
    @test occursin("is not an `Approximation`", only(problems))

    problems = check_scheme(Bare(), samples...)
    @test length(problems) == 1 + length(samples)
    @test occursin("`approximation` raised `MethodError`", problems[1])
    @test all(contains("The tangent of `Bare` raised `MethodError`"), problems[2:end])

    problems = check_scheme(Broken{:none}())
    @test length(problems) == 1
    @test occursin("without sample binaries", only(problems))
end

@testitem "The general tangent puts each rate in the state's layout" setup = [
    VocabularySamples
] begin
    # With the second form of `tangent`, `tangent(binary, q => rate, …)`, the tangent of a
    # scheme is written without naming the fields of a state: each pair gives the rate of
    # change of a quantity that the state stores, and every stored number that is not named
    # has the rate zero.  This item checks, in four number types, that each rate is put in
    # the field of its quantity whatever the order of the pairs, that the other fields are
    # zero, and that the result has the type of the state, all exactly.  A quantity that the
    # state does not store, such as `Ω` or `x`, must be refused with an `ArgumentError` in
    # whose message it is named, and at least one pair is needed.  A failure means that the
    # rate of one number of the state would be added to another by the solver.
    using PostNewtonian: tangent, M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ, Ω, x

    for T ∈ number_types
        binary = sample(T)
        rates = tangent(binary, v => T(5), Φ => T(6))
        @test rates isa typeof(binary.state)
        @test rates == Quasicircular(T.((0, 0, 0, 0, 5, 6))...)
        @test tangent(binary, Φ => T(6), v => T(5)) == rates
        @test tangent(binary, χ₁ˡ => T(3)) == Quasicircular(T.((0, 0, 3, 0, 0, 0))...)
        every = tangent(binary, χ₂ˡ => T(4), M₁ => 1, Φ => 6, M₂ => 2, v => 5, χ₁ˡ => 3)
        @test every == Quasicircular(T.((1, 2, 3, 4, 5, 6))...)
        for q ∈ (Ω, x)
            @test_throws ArgumentError tangent(binary, v => T(5), q => T(1))
            @test_throws "Quantity: `$q`" tangent(binary, q => T(1))
        end
    end
    @test_throws MethodError tangent(sample())
end
