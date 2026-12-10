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
