@testmodule ToyFormulas begin
    # Two state types, a vocabulary, and the modules of invented papers, for the tests of
    # `formulas/`, which is written before the package has a vocabulary of its own.  The
    # formulas are short enough to evaluate by hand, and the comment of each test item names
    # those that it uses.  The masses are in units of the total mass, and `v` is the speed
    # over `c`.
    using PostNewtonian
    using PostNewtonian: PostNewtonian, @pn_reference, BinaryState, BinaryParameters
    using PostNewtonian: NoSpins, Circular

    # A state that stores the two masses and the speed.
    struct Orbit{T} <: BinaryState{3,T}
        M₁::T
        M₂::T
        v::T
    end

    # A state that stores the separation as well.
    struct Separated{T} <: BinaryState{4,T}
        M₁::T
        M₂::T
        v::T
        r::T
    end

    const States = Union{Orbit,Separated}
    PostNewtonian.spin_trait(::Type{<:States}) = NoSpins
    PostNewtonian.orbit_trait(::Type{<:States}) = Circular
    function PostNewtonian.swapped(binary::Binary{<:Orbit})
        state = binary.state
        return Binary(Orbit(state.M₂, state.M₁, state.v), binary.parameters)
    end

    # Parameters that store one number, which the vocabulary calls `Λ`.
    struct Tides{T} <: BinaryParameters
        Λ::T
    end

    # The formatter is turned off for the modules, as it is for the pages, so that a formula
    # looks like the printed one.
    #! format: off
    @pn_reference module Vocabulary
    iscompatible(binary, approximation) = true
    @variable c::PNExpansionVariable{-1} = 1
    @variable G = 1
    @variable M₁, M1
    @variable M₂
    "The total mass."
    @variable M, total_mass = M₁ + M₂
    @variable ν = M₁ * M₂ / M^2
    @variable δ = (M₁ - M₂) / M
    @variable v::PNExpansionVariable{1}
    @variable x::PNExpansionVariable{2} = v^2
    √(::typeof(x)) = v
    @pn_expression r
    c⁻¹exponent(::typeof(r)) = -2
    @variable a₆
    @variable Λ
    end
    PostNewtonian.vocabulary(::Type{<:States}) = Vocabulary

    # A paper with a flux, an energy that leaves one coefficient open, and a separation.
    # The flux is the first three terms of Eq. (483) of Blanchet (2024), which section 3.5
    # of the plan follows from the page to a number.
    @pn_reference module Paper
    import ..Vocabulary: c, G, M, ν, v, x, r, a₆
    function iscompatible(binary, approximation)
        return isnoneccentric(binary) && coordinates(approximation) isa Harmonic
    end

    @pn_expression eq="483" ℱ =
        32c^5 / 5G * ν^2 * x^5 * @pn_expansion(1 + (-1247/336 - 35/12 * ν)x + 4π * x^(3/2))
    @pn_expression E =
        -ν * x / 2 * @pn_expansion(
            1 + (-3/4 - 1/12 * ν)x + (-27/8 + 19/8 * ν - 1/24 * ν^2)x^2 + a₆ * x^3
        )
    @pn_expression r = M / x * @pn_expansion(1 + (-1 + ν/3)x)

    # Expressions that show what is counted inside an expansion.
    @pn_expression with_c = @pn_expansion(1 + c^2 * x + x)
    @pn_expression kept = @pn_expansion(1 + c^2 * x^2)
    @pn_expression potential = @pn_expansion(1 + M / r)
    @pn_expression logarithm = @pn_expansion(1 + x * ln(r(binary, approximation)))
    @pn_expression uncounted = @pn_expansion(1 + ν)
    @pn_expression nothing_here = 0
    @pn_expression counted_zero = @pn_expansion(nothing_here)

    # Expressions that are, and are not, linear in their expansions.
    @pn_expression affine = 3 + 2 * @pn_expansion(1 + x)
    @pn_expression difference = @pn_expansion(1 + x) - 2 * @pn_expansion(x + x^2) / 4
    @pn_expression ratio = 1 / @pn_expansion(1 + x)
    @pn_expression outer = E
    end

    # A paper whose `v` is a speed with no power of `1/c`, defined as the paper does.
    @pn_reference module OwnSpeed
    iscompatible(binary, approximation) = true
    @variable v = 2
    end

    # A flux and an energy that name orders of their own, and expressions made from them.
    @pn_reference module Orders
    import ..Vocabulary: x
    iscompatible(binary, approximation) = true
    @pn_expression ℱ = @pn_expansion(1 + x + x^2 + x^3)
    order_name(::typeof(ℱ)) = :flux
    @pn_expression E = @pn_expansion(1 + 2x + 3x^2 + 4x^3)
    order_name(::typeof(E)) = :energy
    complete_order(::typeof(E), ::Type, ::Type) = 1
    @pn_expression ratio_of_values = ℱ / E
    @pn_expression ratio_of_series = @pn_expansion(ℱ / E)
    @pn_expression factor_outside = E * @pn_expansion(ℱ)
    @pn_expression nested = @pn_expansion(factor_outside)
    @pn_expression called = @pn_expansion(x * E(binary, approximation) + ℱ)
    end

    # A family of modes: two that the paper prints, one that is a plain number, one whose
    # imaginary part begins above its leading term, and the rule for every other, which
    # gives negative `m` from positive `m`, and zero.
    @pn_reference module Modes
    import ..Vocabulary: ν, δ, x
    iscompatible(binary, approximation) = true
    @pn_expression eq="2" H[2, 2] = @pn_expansion(1 + (-107/42 + 55/42 * ν)x + 2π * x^(3/2))
    @pn_expression eq="3" H[2, 1] =
        im/3 * δ * @pn_expansion(x^(1/2) + (-17/28 + 5/7 * ν)x^(3/2))
    @pn_expression H[2, 0] = -5/(14√6)
    @pn_expression H[3, 3] = @pn_expansion(x^(1/2) + 3im * ν * x^3)
    @pn_expression H[ℓ, m] = m < 0 ? @pn_expansion((-1)^ℓ * conj(H[ℓ, -m])) : 0
    order_name(::eltype(H)) = :waveform
    @pn_expression total = @pn_expansion(H[2, 2] + H[2, 1] + H[2, 0] + H[2, -1] + H[3, 1])
    end

    # Formulas whose values are vectors.
    @pn_reference module Vectors
    import ..Vocabulary: ν, v, x
    import StaticArrays: SVector
    iscompatible(binary, approximation) = true
    @variable n̂ = SVector(1, 0, 0)
    @variable λ̂ = SVector(0, 1, 0)
    @pn_expression P⃗ = ν * @pn_expansion(v * n̂ + x * (n̂ × λ̂))
    @pn_expression in_front = @pn_expansion(1 + x) * n̂
    @pn_expression projected = @pn_expansion((v * n̂ + x * λ̂) ⋅ (n̂ + v * λ̂))
    end
    #! format: on

    # An approximation with the package's defaults for everything but what is given.  One
    # number is the order named `default`.
    function at(
        orders; coordinates=Harmonic(), incomplete=KeepIncomplete(), replacements=()
    )
        named = orders isa NamedTuple ? orders : (default=orders,)
        return PNApproximation(
            named, coordinates, ConservedNormCovariant(), incomplete, replacements
        )
    end

    # The binary of section 3.5 of the plan, in the number type `T`.
    orbit(T=Float64) = Binary(Orbit(T(6) / 10, T(4) / 10, T(23) / 100))
end
