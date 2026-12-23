@testsnippet RelationSamples begin
    # Binaries for the tests of the relations between binaries in `src/binaries`: a
    # quasicircular binary of two black holes with unequal masses and spins of opposite
    # signs along `ℓ̂`, and a quasispherical one whose spins and frame point in general
    # directions, both made from exact numbers in the number type `T`.
    using PostNewtonian: Quasispherical
    using Quaternionic: QuatVec, Rotor

    function circular(T=Float64; M₁=6//10, M₂=4//10, χ₁ˡ=3//10, χ₂ˡ=-1//5, v=1//4, Φ=1)
        return BBH(Quasicircular(T.((M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ))...))
    end

    function spherical(T=Float64; M₁=6//10, M₂=4//10, v=1//4, Φ=1)
        χ⃗₁ = QuatVec(T.((1//10, -2//10, 3//10))...)
        χ⃗₂ = QuatVec(T.((-1//10, 1//20, 2//10))...)
        R = Rotor(T.((7//10, 1//10, -3//10, 2//10))...)
        return BBH(Quasispherical(; M₁=T(M₁), M₂=T(M₂), χ⃗₁, χ⃗₂, R, v=T(v), Φ=T(Φ)))
    end
end

@testitem "A state of one type is made from another" setup = [RelationSamples] begin
    # `S(binary)` makes a state of the type `S` from the values on `binary` of the
    # quantities that the fields of `S` store.  This item checks that a quasicircular state
    # made from its own binary is that state, exactly; that the quasispherical state made
    # from a quasicircular binary equals the one built from the same numbers by keywords,
    # and gives back the quasicircular state, to within `ϵ = 8eps(T)`, since the spins
    # along `ℓ̂` are read through a rotor; that the number type of the binary is kept, or
    # changed when it is named, as in `Quasicircular{BigFloat}(binary)`; that the result
    # is inferred; and that a state with a field that is not a quantity raises an error
    # that names the field.  A failure means that a state made from a binary would
    # describe a different binary.
    using PostNewtonian: BinaryState
    using Quaternionic: 𝐤
    using Test: @inferred

    struct Spelled{T} <: BinaryState{2,T}
        M₁::T
        Phi::T
    end

    for T ∈ (Float64, BigFloat)
        ϵ = 8eps(T)
        binary = circular(T)
        state = binary.state
        @test Quasicircular(binary) === state
        @test (@inferred Quasicircular(binary)) isa Quasicircular{T}

        made = @inferred Quasispherical(binary)
        @test made isa Quasispherical{T}
        built = Quasispherical(;
            M₁=state.M₁,
            M₂=state.M₂,
            χ⃗₁=(0, 0, state.χ₁ˡ),
            χ⃗₂=(0, 0, state.χ₂ˡ),
            R=exp(state.Φ / 2 * 𝐤),
            state.v,
            state.Φ,
        )
        @test made ≈ built rtol = ϵ
        @test Quasicircular(BBH(made)) ≈ state rtol = ϵ
    end

    binary = circular()
    @test Quasicircular{BigFloat}(binary) == map(big, binary.state)
    @test Quasispherical{Float32}(spherical()) isa Quasispherical{Float32}
    @test Quasispherical(spherical()) === spherical().state
    @test_throws "Field: `Phi`" Spelled(binary)
end
