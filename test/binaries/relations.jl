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

@testitem "`solved` inverts a formula with its derivatives" setup = [RelationSamples] begin
    # `solved(binary, q => value, approximation; varying)` finds by Newton's method the
    # binary in which the PN expression `q` has the given value, by varying the stored
    # variable `varying`.  This item takes the binding energy `E` of the quasicircular
    # sample at `v = 3/10` and checks that solving `ℰ => E` from `v = 1/4` gives back
    # `v = 3/10` to within `ϵ = 8eps(T)`, in `Float64` and `BigFloat`, and that the other
    # stored values are unchanged, exactly.  It also differentiates the solution with
    # respect to `E` with dual numbers of ForwardDiff: by the implicit-function theorem,
    # the derivative must be `1 / Derivative(ℰ, v)` at the root, to within `ϵ = 8eps()`,
    # so a derivative that stopped short of the root, or that was lost, fails by far more.
    # This doesn't detect a missing final step, because the step that is found to be
    # small already starts from a root that is accurate to rounding.  A variable that the
    # state doesn't store raises an `ArgumentError`, and a toy expression without a root,
    # `v² + 1`, raises one after 50 steps.  Under `PNApproximation(7//2)`, `ℰ` has a minimum
    # near `v = 0.53`, and a start at `v = 1/20` for the energy at `v = 0.22` crosses it to
    # a root with `v < 0`, which must raise an `ArgumentError` that gives this `v`.
    # Finally, `ℰ` depends weakly on `χ₁ˡ`, so rounding moves `χ₁ˡ` by more than the test
    # of the step allows; on the aligned projection of a binary drawn from the prior,
    # solving for `χ₁ˡ` under `PNApproximation()` must stop on the residual and give back
    # the energy to within `ϵ = 8eps()`.  A failure means that a binary built to have a
    # given energy would not have it, or would not be a binary, or that a derivative
    # through the solution would be wrong.
    using PostNewtonian: solved, with, ℰ, v, x, χ₁ˡ, Derivative, @formulas
    using ForwardDiff: ForwardDiff

    @formulas module Rootless
    import PostNewtonian: v
    iscompatible(binary, approximation) = true
    @pn_expression f = v^2 + 1
    end

    approximation = PNApproximation()
    for T ∈ (Float64, BigFloat)
        ϵ = 8eps(T)
        binary = circular(T)
        E = ℰ(with(binary; v=T(3) / 10), approximation)
        root = solved(binary, ℰ => E, approximation; varying=v)
        @test v(root) ≈ T(3) / 10 rtol = ϵ
        @test root.state == with(binary; v=v(root)).state
        @test root.parameters === binary.parameters
    end

    ϵ = 8eps()
    binary = circular()
    E = ℰ(with(binary; v=0.3), approximation)
    slope = ForwardDiff.derivative(
        e -> v(solved(binary, ℰ => e, approximation; varying=v)), E
    )
    @test slope ≈ 1 / Derivative(ℰ, v)(with(binary; v=0.3), approximation) rtol = ϵ

    @test_throws "Variable: `x`" solved(binary, ℰ => E, approximation; varying=x)
    @test_throws "within 50 steps" solved(binary, Rootless.f => 0, approximation; varying=v)

    early = PNApproximation(7//2)
    E = ℰ(with(binary; v=0.22), early)
    @test_throws "Got `v = -0.69" solved(with(binary; v=0.05), ℰ => E, early; varying=v)

    drawn = BBH(
        Quasicircular(
            0.5490300330591996,
            0.45096996694080044,
            -0.1534147979467883,
            -0.19042231070775456,
            0.2,
            0.0,
        ),
    )
    E = ℰ(with(drawn; χ₁ˡ=0.2), approximation)
    @test ℰ(solved(drawn, ℰ => E, approximation; varying=χ₁ˡ), approximation) ≈ E rtol = ϵ
end

@testitem "`solved` reaches the precision of the binary, not of the value" setup = [
    RelationSamples
] begin
    # The value that `solved` is given may be a `Float64`, as in `ℰ => -0.01`, on a binary
    # of `BigFloat`.  The iteration stops when the PN expression equals the value to within
    # a few roundings, which have to be those of `BigFloat`.  This item solves `ℰ` for a
    # value given as a `Float64` and converted to `BigFloat`, and checks that `ℰ` of the
    # result equals it to within `ϵ = 8eps(BigFloat)`.  From the same start, an iteration
    # that stopped at the roundings of `Float64` gave an energy wrong by about `4e13` times
    # `eps(BigFloat)`.  A failure means that a binary of `BigFloat` would be built with
    # fewer correct digits than its number type has.
    using PostNewtonian: solved, with, ℰ, v

    ϵ = 8eps(BigFloat)
    approximation = PNApproximation()
    start = with(circular(BigFloat); v=0.20823561827678175)
    E = -0.00478138779620191
    for value ∈ (E, big(E))
        root = solved(start, ℰ => value, approximation; varying=v)
        @test ℰ(root, approximation) ≈ value rtol = ϵ
    end
end

@testitem "`solved` accepts a spin of 1 and names a number outside its domain" setup = [
    RelationSamples
] begin
    # The result of `solved` has to be a binary: the masses are positive, the magnitudes of
    # the spins are at most 1, and `v` is between 0 and 1.  This item solves the toy
    # expression `M₁ + χ₁ˡ + v` for each of its variables, so that the root is known, and
    # checks, to within `ϵ = 8eps()`, that a spin of 1 in either direction is found; and
    # that a mass of 0 or below, a spin of 1.01, and a `v` below 0 or above 1 each raise an
    # `ArgumentError` that gives the name and the value of what is outside, which for a
    # spin is the entry `χ₁deficit = 1 - |χ⃗₁|²` of `validity`.  Then it solves for `v` on
    # binaries that already have a spin of magnitude 1, one of them along a direction in
    # which rounding makes `χ₁deficit` negative.  The parameters of a type that a user
    # defines must be kept, and a state that declares a vocabulary of its own, without
    # masses or spins, must not be tested by the domain of the package's `v`.  A failure
    # means that `solved` would refuse a binary that the package accepts, or return
    # numbers that do not describe one.
    using PostNewtonian: solved, with, validity, M₁, χ₁ˡ, v, @formulas
    using PostNewtonian: BinaryState, BinaryParameters

    @formulas module Toy
    import PostNewtonian: M₁, χ₁ˡ, v
    iscompatible(binary, approximation) = true
    @pn_expression total = M₁ + χ₁ˡ + v
    @pn_expression square = v^2
    end

    struct Radii{T} <: BinaryParameters
        radius₁::T
        radius₂::T
    end
    struct Moving{T} <: BinaryState{2,T}
        u::T
        w::T
    end
    @formulas module MovingVariables
    iscompatible(binary, approximation) = true
    @variable u
    @variable w
    @pn_expression square = u^2
    end
    using .MovingVariables: u
    PostNewtonian.vocabulary(::Type{<:Moving}) = MovingVariables

    ϵ = 8eps()
    approximation = PNApproximation()
    binary = circular()
    function root(varying, value)
        goal = Toy.total(binary, approximation) + value - varying(binary)
        return solved(binary, Toy.total => goal, approximation; varying)
    end
    @test χ₁ˡ(root(χ₁ˡ, 1)) ≈ 1 rtol = ϵ
    @test χ₁ˡ(root(χ₁ˡ, -1)) ≈ -1 rtol = ϵ
    @test_throws "Got `χ₁deficit = -0.0201" root(χ₁ˡ, 1.01)
    @test_throws "Got `χ₁deficit = -0.0201" root(χ₁ˡ, -1.01)
    @test_throws "Got `M₁ = -0.1" root(M₁, -0.1)
    @test_throws "Got `M₁ = 0.0`" solved(
        with(binary; χ₁ˡ=0, v=0.25), Toy.total => 0.25, approximation; varying=M₁
    )
    @test_throws "Got `v = -0.1" root(v, -0.1)
    @test_throws "Got `v = 1.1" root(v, 1.1)

    tilted = with(spherical(); χ₁ˣ=1 / √3, χ₁ʸ=1 / √3, χ₁ᶻ=1 / √3)
    @test validity(tilted).χ₁deficit < 0
    for extremal ∈ (circular(; χ₁ˡ=1), circular(; χ₂ˡ=-1), tilted)
        found = solved(extremal, Toy.square => 0.09, approximation; varying=v)
        @test v(found) ≈ 0.3 rtol = ϵ
    end

    radii = Radii(12.5, 0.8)
    found = solved(
        Binary(binary.state, radii), Toy.square => 0.09, approximation; varying=v
    )
    @test found.parameters === radii

    moving = Binary(Moving(1.0, 0.0))
    found = solved(moving, MovingVariables.square => 4, approximation; varying=u)
    @test u(found) ≈ 2 rtol = ϵ
end

@testitem "`with` and `solved` keep a star of a wider type" setup = [RelationSamples] begin
    # A binary made as `Binary(state, Bodies(…))` may store a neutron star whose number
    # type is wider than that of the state, such as a star of `BigFloat`, or of the dual
    # numbers of ForwardDiff, beside a state of `Float64`.  This item changes `v` of both
    # such binaries to a `Float64`, and checks, exactly, that the star is unchanged, that
    # the state is still one of `Float64`, and that the result is inferred.  Then it solves
    # for the `v` at which the binding energy `ℰ` is -0.01, and checks that the star is
    # unchanged, that `ℰ` of the result is -0.01 to within `ϵ = 8eps()`, and that the
    # derivative of that `ℰ` with respect to the star's `Λ` is zero to within `ϵ`, since
    # `ℰ` was given.  Last, the latest frequency at which an evolution ends by default, `Ω`
    # at `v = 1`, is `1 / M = 1`.  A failure means that the digits or the derivatives of a
    # star's parameters would be lost, or that an error would be raised, because a dual
    # number can't be converted to a `Float64`.
    using PostNewtonian: with, solved, default_Ωₗ, ℰ, v, Bodies, BlackHole, NeutronStar
    using ForwardDiff: Dual, partials
    using Test: @inferred

    ϵ = 8eps()
    approximation = PNApproximation()
    precise = NeutronStar(big(4001) / 10, big(6), big(12))
    dual = NeutronStar(Dual(400.0, 1.0), Dual(6.0, 0.0), Dual(12.0, 0.0))
    for star ∈ (precise, dual)
        binary = Binary(circular().state, Bodies(BlackHole(), star))
        changed = @inferred with(binary; v=0.3)
        @test changed.state === with(circular(); v=0.3).state
        @test changed.parameters === binary.parameters

        root = solved(binary, ℰ => -0.01, approximation; varying=v)
        @test root.parameters === binary.parameters
        @test ℰ(root, approximation) ≈ -0.01 rtol = ϵ
        @test all(≤(ϵ) ∘ abs, partials(ℰ(root, approximation)))
        @test default_Ωₗ(binary) ≈ 1 rtol = ϵ
    end
end

@testitem "`with` copies an approximation with some of its parts changed" begin
    # `with(approximation; parts...)` makes a copy of a `PNApproximation` in which each
    # part that is given replaces the old one whole, and the others are kept.  This item
    # changes the coordinates and the rule for incomplete orders, and checks that the
    # orders and the replacements are kept, exactly.  A part that a `PNApproximation`
    # doesn't have raises an `ArgumentError`, and so does a replacement appended for a
    # quantity that the approximation already replaces, such as the default of the gauge
    # constant `r₀′`, which the approximation would otherwise ignore without a word.  A
    # failure means that a copy would lose a part or keep a value that the caller meant to
    # change.
    using PostNewtonian: with, orders, coordinates, incomplete, replacements, r₀′, r
    using PostNewtonian: ADM, TruncateIncomplete

    approximation = PNApproximation(4)
    changed = with(approximation; coordinates=ADM(), incomplete=TruncateIncomplete())
    @test orders(changed) === orders(approximation)
    @test coordinates(changed) === ADM()
    @test incomplete(changed) === TruncateIncomplete()
    @test replacements(changed) === replacements(approximation)
    added = with(approximation; replacements=(replacements(approximation)..., r => 10))
    @test replacements(added) === (replacements(approximation)..., r => 10)
    @test_throws ArgumentError with(approximation; order=3)
    @test_throws ArgumentError with(
        approximation; replacements=(replacements(approximation)..., r₀′ => 2.0)
    )
    @test_throws ArgumentError PNApproximation(4, r₀′ => 2.0, r₀′ => 3.0)
end

@testitem "`fixed_point` finds the fixed point of a map, with its derivatives" begin
    # `fixed_point(f, start)` applies `f` from `start` until a step is smaller than a few
    # roundings, and then takes one more step, so that dual numbers hold the derivatives
    # of the fixed point.  The map `y ↦ s + sin(y)/16` contracts by a factor of 16 or
    # more, and its fixed point `y` must satisfy `f(y) == y` to within `ϵ = 8eps(T)`, in
    # `Float64` and `BigFloat`.  Its derivative with respect to `s`, through dual numbers
    # of ForwardDiff, must be `1 / (1 - cos(y)/16)`, by the implicit-function theorem, to
    # within `ϵ`, so a derivative that was lost fails by far more.  The last step is tested
    # with the map `y ↦ s + κ sin(y)`, where `κ = 1e-9`, started at its fixed point.  The
    # first step then converges, and its derivative is wrong by `κ cos(y)`, about `5e-10`,
    # while after one more step the error is about `κ²`, far below `ϵ`.  The number of steps
    # allowed must grow with the precision: the map `y ↦ 1 + 2y/3`, whose fixed point is 3,
    # contracts so slowly that it takes about 90 steps in `Float64` and 440 in `BigFloat`.
    # A map without a fixed point, `y ↦ y + 1`, raises an `ErrorException`.
    using PostNewtonian: fixed_point
    using ForwardDiff: ForwardDiff

    f(s) = y -> s + sin(y) / 16
    for T ∈ (Float64, BigFloat)
        ϵ = 8eps(T)
        y = fixed_point(f(one(T)), one(T))
        @test f(one(T))(y) ≈ y rtol = ϵ
        @test fixed_point(y -> 1 + 2y / 3, one(T)) ≈ 3 rtol = ϵ
    end
    ϵ = 8eps()
    y = fixed_point(f(1.0), 1.0)
    derivative = ForwardDiff.derivative(s -> fixed_point(f(s), one(s)), 1.0)
    @test derivative ≈ 1 / (1 - cos(y) / 16) rtol = ϵ

    κ = 1e-9
    y = fixed_point(y -> 1.0 + κ * sin(y), 1.0)
    derivative = ForwardDiff.derivative(s -> fixed_point(y -> s + κ * sin(y), y), 1.0)
    @test derivative ≈ 1 / (1 - κ * cos(y)) rtol = ϵ
    @test_throws ErrorException fixed_point(y -> y + 1, 0.0)
end
