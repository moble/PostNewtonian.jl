@testitem "Undeclared state types are all inclusive" setup = [ToyStates] begin
    # A new state type declares only the restrictions that it guarantees, so one that
    # declares nothing must be treated as able to describe anything: spins in any direction
    # on any orbit.  Every restriction is then false for it.  A failure would mean that a
    # formula for a restricted kind of binary could be applied silently to a general one.
    using PostNewtonian: spin_trait, orbit_trait, GenericSpins, AnyOrbit
    using PostNewtonian: isbound, isnoneccentric, isnonspinning, isspinaligned

    S = ToyStates.Undeclared{Float64}
    @test spin_trait(S) === GenericSpins
    @test orbit_trait(S) === AnyOrbit
    @test !isnonspinning(S)
    @test !isspinaligned(S)
    @test !isnoneccentric(S)
    @test !isbound(S)
end

@testitem "Each predicate follows from the two traits" setup = [ToyStates] begin
    # The eight predicates are defined from the two traits and from nothing else.  This item
    # makes a state type for each of the nine pairs of traits and compares every predicate
    # with its definition written out, as a statement about the pair.  It also checks that
    # the restrictions nest: nonspinning implies aligned, and noneccentric implies bound.  A
    # failure names the pair of traits for which a predicate is wrong.
    using PostNewtonian: isbound, iseccentric, iseccentricnonprecessing, isnoneccentric
    using PostNewtonian: isnonspinning, isquasicircular, isquasispherical, isspinaligned
    using PostNewtonian:
        NoSpins,
        AlignedSpins,
        GenericSpins,
        QuasicircularOrbit,
        Bound,
        AnyOrbit,
        spin_trait,
        orbit_trait

    spins = (NoSpins, AlignedSpins, GenericSpins)
    orbits = (QuasicircularOrbit, Bound, AnyOrbit)

    for Sp ∈ spins, Or ∈ orbits
        S = ToyStates.Toy{Sp,Or,Float64}
        @testset "$Sp, $Or" begin
            @test spin_trait(S) === Sp
            @test orbit_trait(S) === Or

            @test isnonspinning(S) == (Sp === NoSpins)
            @test isspinaligned(S) == (Sp !== GenericSpins)
            @test isnoneccentric(S) == (Or === QuasicircularOrbit)
            @test isbound(S) == (Or !== AnyOrbit)

            @test isquasicircular(S) == (Or === QuasicircularOrbit && Sp !== GenericSpins)
            @test isquasispherical(S) == (Or === QuasicircularOrbit)
            @test iseccentric(S) == (Or !== QuasicircularOrbit)
            @test iseccentricnonprecessing(S) ==
                (Or !== QuasicircularOrbit && Sp !== GenericSpins)

            @test !isnonspinning(S) || isspinaligned(S)
            @test !isnoneccentric(S) || isbound(S)
        end
    end
end

@testitem "A trait is the same for a type, a state, and a binary" setup = [ToyStates] begin
    # A trait belongs to the type of a state, and it is asked for with whatever is at hand:
    # the state type, a state, a binary, or the type of a binary.  All four have to give the
    # same answer, and so do the predicates.  A failure means that one of the methods that
    # pass the question on to the state type is missing or wrong.
    using PostNewtonian: AlignedSpins, QuasicircularOrbit, spin_trait, orbit_trait
    using PostNewtonian: iseccentric, isnonspinning, isquasicircular

    state = ToyStates.Toy{AlignedSpins,QuasicircularOrbit}(0.25, 1.5)
    binary = Binary(state)

    for x ∈ (typeof(state), state, binary, typeof(binary))
        @test spin_trait(x) === AlignedSpins
        @test orbit_trait(x) === QuasicircularOrbit
        @test isquasicircular(x)
        @test !isnonspinning(x)
        @test !iseccentric(x)
    end
end

@testitem "A predicate is settled when the code is compiled" setup = [ToyStates] begin
    # The domain of a formula module is a conjunction of predicates, which every formula
    # of the module checks first.  The check may cost nothing when the code runs only if the
    # compiler can work out each predicate from the type of the binary.  Here each predicate
    # is put into a type, `Val`, and Julia is asked whether it can infer that type.  A
    # failure means that a formula's check of its domain has become a branch at run time.
    using PostNewtonian: AlignedSpins, Bound
    using PostNewtonian: isbound, iseccentric, iseccentricnonprecessing, isnoneccentric
    using PostNewtonian: isnonspinning, isquasicircular, isquasispherical, isspinaligned

    binary = Binary(ToyStates.Toy{AlignedSpins,Bound}(0.25, 1.5))
    predicates = (
        isnonspinning,
        isspinaligned,
        isnoneccentric,
        isbound,
        isquasicircular,
        isquasispherical,
        iseccentric,
        iseccentricnonprecessing,
    )

    settled(predicate, binary) = Val(predicate(binary))
    for predicate ∈ predicates
        @test (@inferred settled(predicate, binary)) === Val(predicate(binary))
    end
end
