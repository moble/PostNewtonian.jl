# Fill an array with radiated mode weights of one family at one instant, in the co-orbital
# frame.

"""
    spin_weight(family)
    spin_weight(waveform)

The spin weight of the members of a family of modes, or of the family of the modes of a
[`Waveform`](@ref): −2 for the strain `h`, and 0 for the supermomentum `Ψ_M`.

A mode `(ℓ, m)` of spin weight `s` exists only where `ℓ ≥ |s|`, so
[`mode_weights!`](@ref) sets every mode with a smaller `ℓ` to zero.  The spin weight of a
family is declared with a method of this function, as in `spin_weight(::typeof(h)) = -2`.
"""
function spin_weight end
spin_weight(::typeof(h)) = -2
spin_weight(::typeof(Ψ_M)) = 0

# The position of the mode `(ℓ, m)` in a vector of modes that starts at `ℓₘᵢₙ`, and the
# number of modes from `ℓₘᵢₙ` through `ℓₘₐₓ`, in the order of SphericalFunctions.
mode_index(ℓₘᵢₙ, ℓ, m) = ℓ^2 - ℓₘᵢₙ^2 + ℓ + m + 1
function mode_count(ℓₘᵢₙ, ℓₘₐₓ)
    0 ≤ ℓₘᵢₙ ≤ ℓₘₐₓ || throw(
        ArgumentError(
            "\nThe modes run from `ℓₘᵢₙ` through `ℓₘₐₓ`, and these need\n" *
            "`0 ≤ ℓₘᵢₙ ≤ ℓₘₐₓ`.\n" *
            "Got `ℓₘᵢₙ = $ℓₘᵢₙ` and `ℓₘₐₓ = $ℓₘₐₓ`.\n" *
            "See the docstring of `mode_weights!`.",
        ),
    )
    return (ℓₘₐₓ + 1)^2 - ℓₘᵢₙ^2
end

"""
    mode_weights!(w, family, binary, approximation; ℓₘᵢₙ=2, ℓₘₐₓ)

Fill `w` with the modes of one family of `binary` at one instant, in the co-orbital frame.

The mode weights are the coefficients of the modes, which are the values of the members of
the family, such as `h[ℓ, m]`, for every `(ℓ, m)` from `ℓₘᵢₙ` through `ℓₘₐₓ`.  They are in
the order of SphericalFunctions.jl: by `ℓ`, and by `m` from `-ℓ` through `ℓ` for each `ℓ`,
so `w` has `(ℓₘₐₓ + 1)^2 - ℓₘᵢₙ^2` entries.  Each member is evaluated under `approximation`,
so its series are truncated at the [`order`](@ref) that the approximation gives for it.  The
modes whose `ℓ` is less than the magnitude of the [`spin_weight`](@ref) of the family do not
exist, and are set to zero.  `w` is returned.
"""
function mode_weights!(
    w::AbstractVector,
    family::Family,
    binary::Binary,
    approximation::Approximation;
    ℓₘᵢₙ=2,
    ℓₘₐₓ,
)
    return mode_weights!(w, family, binary, approximation, Val(ℓₘᵢₙ), Val(ℓₘₐₓ))
end

# The loop over the modes is written out when the code is compiled, because the type of
# each member has its indices as parameters, so a loop at run time would dispatch on each.
@generated function mode_weights!(
    w::AbstractVector,
    family::Family,
    binary::Binary,
    approximation::Approximation,
    ::Val{ℓₘᵢₙ},
    ::Val{ℓₘₐₓ},
) where {ℓₘᵢₙ,ℓₘₐₓ}
    assignments = (
        :(w[$(mode_index(ℓₘᵢₙ, ℓ, m))] = if $ℓ < smallest
            zero(eltype(w))
        else
            family[$ℓ, $m](binary, approximation)
        end) for ℓ ∈ ℓₘᵢₙ:ℓₘₐₓ for m ∈ (-ℓ):ℓ
    )
    return quote
        length(w) == mode_count(ℓₘᵢₙ, ℓₘₐₓ) || throw(
            ArgumentError(
                "\nThe vector of modes needs one entry for each mode from\n" *
                "`ℓₘᵢₙ` through `ℓₘₐₓ`, which makes `(ℓₘₐₓ + 1)^2 - ℓₘᵢₙ^2`.\n" *
                "Got `$(length(w))` entries, with `ℓₘᵢₙ = $ℓₘᵢₙ` and `ℓₘₐₓ = $ℓₘₐₓ`.\n" *
                "See the docstring of `mode_weights!`.",
            ),
        )
        smallest = abs(spin_weight(family))
        $(assignments...)
        return w
    end
end

"""
    h!(w, binary, approximation; ℓₘᵢₙ=2, ℓₘₐₓ)

Fill `w` with the modes of the strain: [`mode_weights!`](@ref) for the family `h`.
"""
function h!(w::AbstractVector, binary::Binary, approximation::Approximation; ℓₘᵢₙ=2, ℓₘₐₓ)
    return mode_weights!(w, h, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)
end

"""
    Ψ_M!(w, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)

Fill `w` with the modes of the Moreschi supermomentum: [`mode_weights!`](@ref) for the
family `Ψ_M`.
"""
function Ψ_M!(w::AbstractVector, binary::Binary, approximation::Approximation; ℓₘᵢₙ, ℓₘₐₓ)
    return mode_weights!(w, Ψ_M, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)
end
