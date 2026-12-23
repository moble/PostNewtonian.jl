@testmodule BrokenStates begin
    # Toy state types, each of which breaks the contract of a state in one way, for the
    # tests of `check_state`.  Each has the six fields of `Quasicircular`, which
    # `check_state` evaluates on a random binary to make its sample, except where a field
    # is the fault.
    using PostNewtonian:
        PostNewtonian, @formulas, BinaryState, AlignedSpins, NoneccentricOrbit

    # A field is named by the ASCII spelling of a quantity, which formulas cannot read.
    struct Misnamed{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        Phi::T
    end

    # A field stores the gauge constant `r₀′`, which a random binary does not determine.
    struct Undetermined{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        r₀′::T
    end

    # The constructor raises an error for every value.
    struct Picky{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        Φ::T
        function Picky(M₁::T, M₂::T, χ₁ˡ::T, χ₂ˡ::T, v::T, Φ::T) where {T}
            throw(DomainError(M₁, "This toy state cannot be made."))
        end
    end

    # The spin trait is not known from the type.
    struct Undecided{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        Φ::T
    end

    # A mutable state, which is not `isbits`.
    mutable struct Mutable{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        Φ::T
    end

    # A state without parameters, traits, or formulas.
    struct Bare <: BinaryState{6,Float64}
        M₁::Float64
        M₂::Float64
        χ₁ˡ::Float64
        χ₂ˡ::Float64
        v::Float64
        Φ::Float64
    end

    # Its rotor raises an error, the type of its first spin is not inferred, and its
    # second spin allocates.
    struct Flawed{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        Φ::T
    end

    # Its rotor is a `Float64` whatever the number type of the state.
    struct Drifting{T} <: BinaryState{6,T}
        M₁::T
        M₂::T
        χ₁ˡ::T
        χ₂ˡ::T
        v::T
        Φ::T
    end

    const Declared = Union{Picky,Mutable,Flawed,Drifting}
    PostNewtonian.spin_trait(::Type{<:Declared}) = AlignedSpins
    PostNewtonian.orbit_trait(::Type{<:Declared}) = NoneccentricOrbit
    PostNewtonian.spin_trait(::Type{<:Undecided}) = Base.inferencebarrier(AlignedSpins)
    PostNewtonian.orbit_trait(::Type{<:Undecided}) = NoneccentricOrbit

    @formulas module Formulas
    import PostNewtonian: R, χ⃗₁, χ⃗₂, Φ, χ₁ˡ, χ₂ˡ
    import Quaternionic: 𝐤
    import ..Undecided, ..Mutable, ..Flawed, ..Drifting
    iscompatible(binary, approximation) = true

    @variable R(binary::Binary{<:Union{Undecided,Mutable}}) = exp(Φ / 2 * 𝐤)
    @variable χ⃗₁(binary::Binary{<:Union{Undecided,Mutable,Drifting}}) = χ₁ˡ * 𝐤
    @variable χ⃗₂(binary::Binary{<:Union{Undecided,Mutable,Drifting}}) = χ₂ˡ * 𝐤

    @variable R(binary::Binary{<:Flawed}) = Base.error("This rotor is not written.")
    @variable χ⃗₁(binary::Binary{<:Flawed}) = Φ > 10 ? χ₁ˡ * 𝐤 : χ₁ˡ
    @variable χ⃗₂(binary::Binary{<:Flawed}) = Base.oftype(χ₂ˡ, Base.big(χ₂ˡ)) * 𝐤

    @variable R(binary::Binary{<:Drifting}) = exp(Base.Float64(Φ / 2) * 𝐤)
    end
end

@testitem "Each trait requires the variables that a state supplies" begin
    # A state type supplies each variable that its traits require, by storing it or by a
    # formula in the file of the state: the spins `χ⃗₁` and `χ⃗₂` for every spin trait,
    # the masses and the frame rotor `R` for every orbit trait, and `v` and `Φ` as well
    # for a quasicircular orbit.  A narrower trait requires everything that a wider one
    # does.  The comparisons are exact.  With a variable missing, a state would pass its
    # check and then fail inside the first formula that names the variable.
    using PostNewtonian: required_variables, M₁, M₂, R, v, Φ, χ⃗₁, χ⃗₂
    using PostNewtonian:
        GenericSpins, AlignedSpins, NoSpins, AnyOrbit, Bound, NoneccentricOrbit

    for trait ∈ (GenericSpins, AlignedSpins, NoSpins)
        @test required_variables(trait) === (χ⃗₁, χ⃗₂)
    end
    for trait ∈ (AnyOrbit, Bound)
        @test required_variables(trait) === (M₁, M₂, R)
    end
    @test required_variables(NoneccentricOrbit) === (M₁, M₂, R, v, Φ)

    narrower = (
        AlignedSpins => GenericSpins,
        NoSpins => AlignedSpins,
        Bound => AnyOrbit,
        NoneccentricOrbit => Bound,
    )
    for (narrow, wide) ∈ narrower
        @test issubset(required_variables(wide), required_variables(narrow))
    end
end

@testitem "Every breach of the contract of a state is reported" setup = [BrokenStates] begin
    # `check_state(S)` returns one sentence for each problem of the state type `S`, and
    # this item shows each kind of problem once, on the toy states of `BrokenStates`: a
    # field that is not a quantity, and a quantity that a random binary does not
    # determine, either of which stops the check before a sample is made; a constructor
    # that raises an error; a trait that is not a constant, with the predicates that
    # follow from it; a state that is not `isbits`; a state type without parameters,
    # which does not supply its variables and does not survive a change of number type; a
    # variable that raises an error, one whose type is not inferred, and one that
    # allocates; and a variable that does not follow the number type of the state.  Each
    # list is compared in its length and in a phrase of each sentence.  A failure means
    # that `check_state` would pass a state type that breaks its contract, or report one
    # that upholds it.
    using PostNewtonian: check_state
    using .BrokenStates:
        Misnamed, Undetermined, Picky, Undecided, Mutable, Bare, Flawed, Drifting

    # The phrases of the sentences of each toy state, in the order of the report.
    phrases = (
        Misnamed => ("field `Phi`",),
        Undetermined =>
            ("quantity `r₀′` of the field `r₀′` raised `MissingApproximation`",),
        Picky => ("the constructor raised `DomainError`",),
        Undecided => (
            "`spin_trait` of",
            "`isnonspinning` of",
            "`isspinaligned` of",
            "`isquasicircular` of",
        ),
        Mutable => ("is not `isbits`",),
        Bare => (
            "variable `R` nor gives it a formula",
            "variable `χ⃗₁` nor gives it a formula",
            "variable `χ⃗₂` nor gives it a formula",
            "to `Float32` gave the type",
            "to `BigFloat` gave the type",
        ),
        Flawed => (
            "`R` raised `ErrorException`",
            "cannot infer the type of the variable `χ⃗₁`",
            "The variable `χ⃗₂` allocates",
        ),
        Drifting => (
            "the variable `R` does not have the number type `Float32`",
            "the variable `R` does not have the number type `BigFloat`",
        ),
    )
    for (S, expected) ∈ phrases
        problems = check_state(S)
        @test length(problems) == length(expected)
        @test all(occursin.(expected, problems))
    end
    @test all(contains("is not a constant"), check_state(Undecided))
end

@testitem "`check_state` checks a sample that the caller makes" setup = [BrokenStates] begin
    # `check_state(state)` makes the checks of `check_state(S)` on the sample `state`, of
    # `Float64`, in place of one made from a random binary, for a state that a random
    # binary does not determine.  This item checks that `Quasicircular` passes on a sample
    # of its own; that the toy state `Mutable` of `BrokenStates` fails on one, as it fails
    # on a random binary, with the same single sentence; and that `Misnamed` is reported
    # for its field on a sample as well.  A failure means that the two methods would judge
    # the same state type differently.
    using PostNewtonian: check_state
    using .BrokenStates: Misnamed, Mutable

    values = (0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    @test isempty(check_state(Quasicircular(values...)))
    @test check_state(Mutable(values...)) == check_state(Mutable)
    @test length(check_state(Mutable(values...))) == 1
    @test any(contains("field `Phi`"), check_state(Misnamed(values...)))
end
