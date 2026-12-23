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

@testitem "`with` changes only the values that it is given" setup = [RelationSamples] begin
    # `with(binary; changes...)` copies a binary with some of its stored values changed,
    # each named in either spelling.  This item checks, exactly, that the named values
    # change and the others do not, for a quasicircular and a quasispherical binary; that
    # the two spellings give the same binary; that the parameters are kept; that a new
    # value of another number type promotes the whole state and a neutron star, as `big`
    # does; that the result is inferred; and that a name that the state does not store, or
    # a value given in both spellings, raises an `ArgumentError` that names it.  A failure
    # means that a changed binary would differ from the original in a value that was not
    # named, or would mix number types.
    using PostNewtonian: with, NeutronStar, BHNS, Λ₂
    using Test: @inferred

    binary = circular()
    @test with(binary; v=0.3, Φ=2).state === Quasicircular(0.6, 0.4, 0.3, -0.2, 0.3, 2.0)
    @test with(binary; v=0.3, Phi=2) === with(binary; v=0.3, Φ=2)
    @test with(binary; chi1_ell=0.5) === with(binary; χ₁ˡ=0.5)
    @test with(binary) === binary
    @test (@inferred with(binary; M1=1, v=0.3)) isa typeof(binary)

    precessing = spherical()
    changed = with(precessing; χ₁ˣ=0.5, R_w=1)
    for (name, value) ∈ zip(fieldnames(Quasispherical), precessing.state)
        @test getfield(changed.state, name) == (
            if name === :χ₁ˣ
                0.5
            elseif name === :Rʷ
                1.0
            else
                value
            end
        )
    end

    star = BHNS(circular().state, NeutronStar(400.0, 6.0, 12.0))
    @test with(star; v=0.3).parameters === star.parameters
    @test Λ₂(with(star; v=0.3)) == 400

    big_binary = with(binary; v=big(3) / 10)
    @test big_binary.state isa Quasicircular{BigFloat}
    for name ∈ (:M₁, :M₂, :χ₁ˡ, :χ₂ˡ, :Φ)
        @test getfield(big_binary.state, name) == big(getfield(binary.state, name))
    end
    @test big_binary.state.v == big(3) / 10
    big_star = with(star; v=big(3) / 10)
    @test big_star.parameters.body₂ isa NeutronStar{BigFloat}
    @test Λ₂(big_star) isa BigFloat
    @test Λ₂(big_star) == 400

    @test_throws ArgumentError with(binary; x=0.1)
    @test_throws "Got `x`." with(binary; x=0.1)
    @test_throws "Got `χ⃗₁`." with(precessing; χ⃗₁=(0, 0, 0))
    @test_throws "given twice" with(binary; Φ=1, Phi=1)
end

@testitem "`with` keeps parameters and bodies whose types a user defines" setup = [
    RelationSamples
] begin
    # The parameters of a binary, and the bodies in `Bodies`, may have types that a user
    # defines.  `with` converts their numbers by `map_numbers`, whose default method returns
    # its argument unchanged, and which has a method for each type that is to be converted.
    # This item changes `v` to a `Float64` and to a `BigFloat`, and checks, exactly, that
    # the toy parameters `Radii` and the toy body `Rigid`, which do not have a method, are
    # unchanged in both cases; that the toy body `Elastic`, which has one, is unchanged in
    # the first case and becomes an `Elastic{BigFloat}` with the same value in the second;
    # and that the results are inferred.  A failure means that `with`, and `solved`, which
    # calls it, would raise an error on such a binary, or change a number that was not
    # named.
    using PostNewtonian: with, BinaryParameters, Bodies, BlackHole
    using Test: @inferred

    struct Radii{T} <: BinaryParameters
        radius₁::T
        radius₂::T
    end
    struct Rigid{T}
        radius::T
    end
    struct Elastic{T}
        radius::T
    end
    PostNewtonian.map_numbers(f, body::Elastic) = Elastic(f(body.radius))

    state = circular().state
    for parameters ∈ (Radii(12.5, 0.8), Bodies(BlackHole(), Rigid(12.5)))
        binary = Binary(state, parameters)
        for new_v ∈ (0.3, big(3) / 10)
            changed = @inferred with(binary; v=new_v)
            @test changed.state == with(BBH(state); v=new_v).state
            @test changed.parameters === parameters
        end
    end

    binary = Binary(state, Bodies(Elastic(12.5), BlackHole()))
    @test (@inferred with(binary; v=0.3)).parameters === binary.parameters
    bodies = (@inferred with(binary; v=big(3) / 10)).parameters
    @test bodies isa Bodies{Elastic{BigFloat},BlackHole}
    @test bodies.body₁.radius == 12.5
end

@testitem "`aligned` keeps the spins' components along `ℓ̂`" setup = [RelationSamples] begin
    # `aligned(binary)` projects a binary on a noneccentric orbit onto a quasicircular
    # binary with the same masses, `v`, `Φ`, and parameters, and with the components of
    # the spins along `ℓ̂`.  This item checks, exactly, that the stored values of the
    # result are those quantities of the quasispherical sample, that `ℓ̂` of the result is
    # `𝐤`, that the parameters of a binary with a neutron star are kept, that `aligned` of
    # a quasicircular binary is that binary, and that the result is inferred.  A toy state
    # whose orbit may be eccentric must raise a `MethodError`, since that projection is not
    # written.  A failure means that a formula for aligned spins would be applied to a
    # binary other than the projection of the one it was given.
    using PostNewtonian: aligned, BinaryState, NeutronStar, BHNS, Λ₂
    using PostNewtonian: M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ, ℓ̂
    using Quaternionic: 𝐤
    using Test: @inferred

    struct Eccentric{T} <: BinaryState{2,T}
        M₁::T
        M₂::T
    end

    for T ∈ (Float64, BigFloat)
        binary = spherical(T)
        projected = @inferred aligned(binary)
        @test projected isa BBH{Quasicircular{T}}
        expected = map(q -> q(binary), (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ))
        @test Tuple(projected.state) == expected
        @test ℓ̂(projected) == 𝐤
        @test aligned(circular(T)).state == circular(T).state
    end

    star = BHNS(spherical().state, NeutronStar(400.0, 6.0, 12.0))
    @test aligned(star).parameters === star.parameters
    @test Λ₂(aligned(star)) == 400
    @test_throws MethodError aligned(Binary(Eccentric(0.6, 0.4)))
end
