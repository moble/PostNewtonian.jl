@testmodule ToyStates begin
    # State types that exist only for the tests of `core/`, which is written before any
    # state of the package is.  `Toy{Sp,Or}` declares the spin trait `Sp` and the orbit trait
    # `Or`, so the tests can make a state type with any pair of traits.  `Undeclared`
    # declares neither.
    using PostNewtonian: PostNewtonian, BinaryState

    struct Toy{Sp,Or,T} <: BinaryState{2,T}
        v::T
        Φ::T
    end
    Toy{Sp,Or}(v::T, Φ::T) where {Sp,Or,T} = Toy{Sp,Or,T}(v, Φ)
    PostNewtonian.spin_trait(::Type{<:Toy{Sp}}) where {Sp} = Sp
    PostNewtonian.orbit_trait(::Type{<:Toy{Sp,Or}}) where {Sp,Or} = Or

    struct Undeclared{T} <: BinaryState{2,T}
        v::T
        Φ::T
    end
end

@testitem "Binary contains a state, parameters, and nothing else" setup = [ToyStates] begin
    # A `Binary` contains its state and its parameters and adds nothing to them, and a state
    # by itself becomes a binary whose parameters are `NoParameters`.  The rest of the
    # package relies on a binary of `Float64` being stored inline, with no pointer in it, so
    # that a vector of them is one block of memory and making one allocates nothing.  A
    # failure of the last test means that a field of `Binary` has lost its concrete type.
    using PostNewtonian: NoParameters

    state = ToyStates.Undeclared(0.25, 1.5)

    binary = Binary(state)
    @test binary.state === state
    @test binary.parameters === NoParameters()
    @test binary === Binary(state, NoParameters())
    @test fieldnames(Binary) == (:state, :parameters)
    @test isbits(binary)
end

@testitem "`map` applies a function to every number of a binary" setup = [ToyStates] begin
    # `map(f, binary)` applies `f` to every number of the state and of the parameters, so
    # `map(big, binary)` is the same binary in `BigFloat`.  This item checks a binary made
    # from a state alone, whose parameters, `NoParameters`, don't store any number and are
    # returned unchanged, with `big` and with a function that doubles its argument.  The
    # values are exact in both number types, so every comparison is exact.  A failure means
    # that a binary would keep part of its numbers in the old number type.
    using PostNewtonian: NoParameters

    state = ToyStates.Undeclared(0.25, 1.5)
    binary = Binary(state)
    @test map(big, binary) isa Binary{ToyStates.Undeclared{BigFloat},NoParameters}
    @test map(big, binary).state == map(big, state)
    @test map(big, binary).parameters === NoParameters()
    @test map(x -> 2x, binary) === Binary(ToyStates.Undeclared(0.5, 3.0))
end

@testitem "A state is a vector that the solver can add to" setup = [ToyStates] begin
    # An ODE solver advances a state by adding a multiple of a tangent to it, and the result
    # has to be a state of the same type, with the same named fields, or a scheme could not
    # read it.  `BinaryState` gets this from StaticArrays' `FieldVector`.  A failure means
    # that the supertype of `BinaryState` no longer provides it.  The numbers are chosen so
    # that the arithmetic is exact in `Float64`.
    state = ToyStates.Undeclared(0.25, 1.5)
    tangent = ToyStates.Undeclared(0.5, 2.0)

    stepped = state + 2 * tangent
    @test stepped isa ToyStates.Undeclared{Float64}
    @test stepped.v == 1.25
    @test stepped.Φ == 5.5
    @test length(state) == 2
    @test state[1] === state.v
end

@testitem "A binary has the number type of its state" setup = [ToyStates] begin
    # An exact number in a formula is evaluated in the number type of the binary, which is
    # that of its state.  This item checks the answer for a float, for a higher precision,
    # and for a dual number, from the type of the binary and from a binary itself.  The
    # comparisons are exact, because the answer is a type.  A wrong answer would evaluate
    # the constants of every formula in the wrong precision.
    using PostNewtonian: numbertype
    using ForwardDiff: Dual

    D = Dual{Nothing,Float64,1}
    for T ∈ (Float32, Float64, BigFloat, D)
        binary = Binary(ToyStates.Undeclared(one(T), one(T)))
        @test numbertype(binary) === T
        @test numbertype(typeof(binary)) === T
    end
end

@testitem "A state keeps its type when its number type changes" setup = [ToyStates] begin
    # A state is evaluated in other number types: in `BigFloat` after `map(big, state)`,
    # and in the dual numbers of a derivative.  StaticArrays alone would turn a parametric
    # state into a plain `SVector`, without the names of its fields, so the package has a
    # method of `similar_type` for every `BinaryState` that keeps the state type and puts
    # the new number type in as its last parameter.  Where that rule does not apply, the
    # answer is StaticArrays' own, which this item compares with the answer for a
    # `FieldVector` of the same fields that is not a state: for a state type with a free
    # parameter, a state type without parameters, one whose last parameter is not its
    # number type, and an array of another size.  The answers are types, so every
    # comparison is exact.  A failure of the first part means that a state would lose the
    # names of its fields inside a derivative, and of the second that `check_state` could
    # not report such a state type.
    using PostNewtonian: NoSpins, NoneccentricOrbit, BinaryState
    using StaticArrays: FieldVector, Size, similar_type
    using ForwardDiff: Dual

    struct Fixed <: BinaryState{2,Float64}
        v::Float64
        Φ::Float64
    end
    struct Labeled{T,L} <: BinaryState{2,T}
        v::T
        Φ::T
    end
    struct Plain{T} <: FieldVector{2,T}
        v::T
        Φ::T
    end
    struct PlainFixed <: FieldVector{2,Float64}
        v::Float64
        Φ::Float64
    end
    struct PlainLabeled{T,L} <: FieldVector{2,T}
        v::T
        Φ::T
    end

    Undeclared, Toy = ToyStates.Undeclared, ToyStates.Toy{NoSpins,NoneccentricOrbit}
    D = Dual{Nothing,Float64,1}
    for T ∈ (Float32, BigFloat, D)
        @test similar_type(Undeclared{Float64}, T) === Undeclared{T}
        @test similar_type(Toy{Float64}, T) === Toy{T}
    end
    state = Undeclared(0.25, 1.5)
    @test map(big, state) isa Undeclared{BigFloat}
    @test big(2) * state isa Undeclared{BigFloat}
    @test map(x -> Dual(x, 1.0), state) isa Undeclared{D}

    for T ∈ (Float32, Float64)
        @test similar_type(Undeclared, T) === similar_type(Plain, T)
    end
    @test similar_type(Fixed, Float64) === Fixed
    @test similar_type(Fixed, Float32) === similar_type(PlainFixed, Float32)
    @test similar_type(Labeled{Float64,:a}, Float64) === Labeled{Float64,:a}
    @test similar_type(Labeled{Float64,:a}, Float32) ===
        similar_type(PlainLabeled{Float64,:a}, Float32)
    @test similar_type(Undeclared{Float64}, Float64, Size(3)) ===
        similar_type(Plain{Float64}, Float64, Size(3))
end
