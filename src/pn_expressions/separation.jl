# `γₚₙ` and `r`, the post-Newtonian parameter and the separation, which the vocabulary
# declares without a formula, and their derivatives with respect to `v`, which are made
# with `Derivative`.

import PostNewtonian: BoheEtAl2012, BoheEtAl2015, Marsat2014, γₚₙ, r, fixed_point, with
import PostNewtonian: replacement, replacements, PNApproximation, NoApproximation
import PostNewtonian: MissingApproximation, Derivative, Dimensionless, M, v, x

"""
    Γ(binary, approximation)

The series of Eq. (4.3) of [BoheEtAl2012](@citet), with the spin–spin terms of
[BoheEtAl2015](@citet) and the spin-cubed term of [Marsat2014](@citet), at the separation
[`r`](@ref) that the approximation gives.

Its 3PN term holds `ln(r / r₀′)`, so [`γₚₙ`](@ref) is the value of `Γ` at the separation
that `γₚₙ` itself gives.  The series is complete through 3PN with aligned spins, and
through 1.5PN with spins in other directions, because the terms quadratic in the components
of the spins across `ℓ̂` are not in any of the reference modules.
"""
@pn_expression Γ = @pn_expansion(
    BoheEtAl2012.γ +
        BoheEtAl2015.γₛₛ(aligned(binary)) +
        terms(Marsat2014.γ(aligned(binary)), 7 / 2, 7 / 2)
)
complete_order(::typeof(Γ), ::Type{<:AlignedSpins}, ::Type{<:NoneccentricOrbit}) = 3
complete_order(::typeof(Γ), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 3 / 2
dimension(::typeof(Γ)) = Dimensionless

"""
    with_separation(approximation, value)

The approximation with the replacement `r => value` added, or the approximation itself
when it already replaces [`r`](@ref).

Every bare name in a formula is read as its value, so the formula of [`γₚₙ`](@ref) calls
this function to give the quantity `r` itself a value.
"""
function with_separation(approximation::PNApproximation, value)
    replacement(approximation, r) === nothing || return approximation
    return with(approximation; replacements=(replacements(approximation)..., r => value))
end
# Without an approximation, the order at which to evaluate `Γ` isn't known.
function with_separation(none::NoApproximation, _)
    return throw(MissingApproximation(Symbol(none.quantity)))
end

# The vocabulary declares both quantities.  Each formula is written for every `Binary`, as a
# method is, because ExplicitImports would take an import used only as `γₚₙ = …` as stale.
@pn_expression γₚₙ(binary::Binary) = fixed_point(x) do γ
    Γ(binary, with_separation(approximation, G * M / (γ * c^2)))
end
@pn_expression r(binary::Binary) = G * M / (γₚₙ * c^2)

"""
    γₚₙ′(binary, approximation)
    inverse_separation_deriv(binary, approximation)

The derivative of [`γₚₙ`](@ref) with respect to [`v`](@ref), with the other numbers that
the state stores held fixed.

It is a [`Derivative`](@ref), taken with dual numbers through the iteration that finds
`γₚₙ`.
"""
@pn_expression γₚₙ′, inverse_separation_deriv = Derivative(γₚₙ, v)

"""
    r′(binary, approximation)
    separation_deriv(binary, approximation)

The derivative of the separation [`r`](@ref) with respect to [`v`](@ref), with the other
numbers that the state stores held fixed.

It is a [`Derivative`](@ref), taken with dual numbers through the iteration that finds
[`γₚₙ`](@ref).
"""
@pn_expression r′, separation_deriv = Derivative(r, v)
