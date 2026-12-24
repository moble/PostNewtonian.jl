# Write `present_package_dynamics.toml`, `present_package_modes.toml`, and
# `present_package_tangents.toml` beside this file: the values that the package computed at
# commit 1a6071dd, before the rewrite, for the quantities of stage 5, so that each formula
# of the rewrite can be compared with them as it is ported.  This file sits beside
# `generate.jl`, which wrote `present_package.toml` for stage 4, and follows its design.
# The old code has the name and UUID of the new, so it runs in a scratch environment that
# develops a copy of it.  From the root of the repository, with `W` set to a new empty
# directory, the commands are these:
#     mkdir $W/PostNewtonianOld
#     git archive 1a6071dd src ext Project.toml | tar -x -C $W/PostNewtonianOld
#     julia +1.12 --project=$W/env \
#         -e 'using Pkg; Pkg.develop(path=ARGS[1]); Pkg.add("TOML")' $W/PostNewtonianOld
#     julia +1.12 --project=$W/env test/reference_values/generate_stage5.jl
# Some of the rewrite's numbers differ from these on purpose, and a comparison must allow
# for each difference:
#   - The ISCO frequency.  Both packages take `f` of Eq. (5) of Hanna et al. (2008), the
#     frequency of the waves, but the old `ΩISCO` is `2π f`, which treats `f` as the
#     orbital frequency, while the rewrite's `Ω_ISCO` is `π f`, half of the old one.  The
#     rewrite's page also types the coefficients of the fit as decimals.
#   - The separation.  The 3PN term of Eq. (4.3) of Bohé et al. (2012) contains
#     `ln(r/r₀′)`.  The old default, `r₀′ = 0`, drops that logarithm, and the rewrite keeps
#     it.  So the old values with `r₀′ = M`, for which the old code solves for `γₚₙ` with
#     the logarithm kept, are stored as well, under `..._with_logarithm`.  The factor `γₚₙ`
#     of `ϖ⃗` in the precession of the orbit has the logarithm in the rewrite too, so
#     `Ω⃗ₚ` differs from 3PN on for that reason alone.
#   - The spin–spin precession.  The old code writes `r = M/v²` in the term of Racine
#     (2008) in `Ω⃗ₚ`, which it places 0.5PN beyond the first term, and in the terms of
#     Kidder (1995) and Racine in `Ω⃗ᵪ₁` and `Ω⃗ᵪ₂`, and the rewrite uses the vocabulary's
#     `r`, so the two differ from 1PN on.  Replacing `r` by `M/v²` removes the difference.
#     The differences are large, because Kidder's and Racine's terms in `Ω⃗ᵪ₁` hold `1/r³`,
#     and the term of Racine in `Ω⃗ₚ` holds `1/r⁵`, three powers from `1/r³` and two from
#     `L⃗_N = μ r² Ω ℓ̂`.  On `precessing_unequal`, the components of `Ω⃗ᵪ₁` across `ℓ̂`
#     differ by 19% at `v = 0.25` and by 45% at `v = 0.375`.  On `precessing` at
#     `v = 0.375`, the `x` component of `Ω⃗ₚ` is `-5.92e-6` at 6PN against the old
#     `-5.34e-5`, and at 1PN and 1.5PN it has the opposite sign; at `v = 0.25` the
#     difference is 10%.
#   - The (0, 0) mode of `Ψ_M`.  The old code adds `-M` to it, while a mode of `Ψ_M = M_B`
#     needs `√(4π)` times a mass, so a comparison subtracts the old constant, `-M`, before
#     it compares.
#   - The modes (8, odd `m`) of `h`.  The old code doesn't have the term of Eq. (330) of
#     Blanchet (2013) at 3.5PN, which is the first term of those modes, and the rewrite
#     does, so the two differ from 3.5PN on.
#   - The range of the up–down instability.  The old code clamps both frequencies to
#     `[0, 1/M]` and gives `1/M` for a binary that is not up–down, and the rewrite's
#     `Ω_ud₊` and `Ω_ud₋` are the frequencies of Gerosa et al. (2015b) for any binary.
#   - Neutron stars.  The old code gives a neutron star the terms of a black hole in the
#     precession and the absorption at the horizons, and the rewrite refuses a binary
#     with a neutron star there, because the terms of Racine (2008) and of Alvi (2001)
#     hold only for black holes.  So those values are stored only for black holes.  The
#     absorption is in every tangent of the TaylorT schemes, so the rewrite refuses to
#     evolve a binary with a neutron star at any order.
#   - The rounding of `κ₊`.  The old code sets `κ` to the integer 1, so `κ₊` is the
#     integer 2, and quotients such as `25 * κ₊ / 6` and `5κ₊ / 6` in the 3PN spin–spin
#     terms of `𝓔`, `𝓕`, and `γₚₙ` are divided in `Float64` before they meet a
#     `BigFloat`.  So from 3PN on, its `BigFloat` values for a binary with spins differ
#     from the exact ones by 1e-23 to 6e-19 of the whole.  The check of the values against
#     a computation in 512 bits doesn't detect it, because the quotient is rounded in the
#     same way at every precision.
#   - The derivative of the energy.  The old `𝓔′`, which FastDifferentiation generates from
#     `𝓔`, holds constants rounded to `Float64`, such as `3.3333333333333335`, from 3PN on.
#     So from there on, the old `BigFloat` rates of `v` in the tangents differ from the
#     exact ones by up to 2.6e-16 of the whole, for every binary.
#   - The tangents.  They differ in the precession alone, for the two reasons above, the
#     separation and its logarithm.  With `r` replaced by `M/v²`, the rates of the masses,
#     the spins, `v`, and `Φ` agree, and the angular velocity of the frame differs by
#     `(γ_old/x - 1) ϖ⃗`, where `γ_old` is the old default of `γₚₙ`.
#   - The evolutions, which aren't stored.  The old code merges the solutions of an
#     evolution in both directions into one with `combine_solutions`, and the rewrite keeps
#     both in its `Trajectory`.  The old code warns of the up–down instability when the
#     spins are nearly but not quite aligned and the range of `v` that is asked for, up to
#     1/2, meets the range of the instability, and the rewrite does when the spins are
#     up–down, however far they are from aligned, and the evolution starts inside the range.

using PostNewtonian:
    PostNewtonian,
    BBH,
    BHNS,
    NSNS,
    𝓔,
    𝓕,
    γₚₙ,
    Ω⃗ₚ,
    Ω⃗ᵪ₁,
    Ω⃗ᵪ₂,
    tidal_heating,
    h!,
    Ψ_M!,
    fISCO,
    ΩISCO,
    estimated_time_to_merger,
    up_down_instability,
    Rotor,
    TaylorT1!,
    TaylorT4!,
    TaylorT5!
using TOML: TOML

pkgversion(PostNewtonian) == v"0.10.10" && isdefined(PostNewtonian, :PNSystem) || error(
    "\nThis script needs PostNewtonian as it was at" *
    "\ncommit 1a6071dd, which is version 0.10.10." *
    "\nGot version `$(pkgversion(PostNewtonian))` from" *
    "\n`$(pkgdir(PostNewtonian))`.",
)

const commit = "1a6071dd33ea68b9032058b0506c34624a3736e2"
const bigfloat_precision = 256

# Every input is a dyadic rational, so it is the same number in every type of float.  The
# spins are given in the inertial frame.  With `R = 1`, the frame of the binary is that
# frame, so `n̂ = x̂`, `λ̂ = ŷ`, `ℓ̂ = ẑ`, and the components of a spin are its components
# along `n̂`, `λ̂`, and `ℓ̂`.  The rotor `(1, 1, 1, 1)/2` rotates by 120° about
# `(1, 1, 1)`, taking `x̂` to `ŷ`, `ŷ` to `ẑ`, and `ẑ` to `x̂`, so that `n̂ = ŷ`, `λ̂ = ẑ`,
# and `ℓ̂ = x̂`; the binary `precessing_rotated` is `precessing` seen in that frame.
const identity_rotor = (1.0, 0.0, 0.0, 0.0)
const rotated = (0.5, 0.5, 0.5, 0.5)
function binary(kind, M₁, M₂, χ⃗₁, χ⃗₂; R=identity_rotor, Λ₁=0.0, Λ₂=0.0)
    return (; kind, M₁, M₂, χ⃗₁, χ⃗₂, R, Λ₁, Λ₂)
end

# The first six are the binaries of `present_package.toml`.  The `opposite` of a binary
# has the spins reversed, and `mixed_spins_swapped` is `mixed_spins` with its bodies
# exchanged, so that the body with the larger mass is body 2.
const binaries = [
    "equal_mass_nonspinning" => binary("BBH", 0.5, 0.5, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
    "unequal_mass_nonspinning" =>
        binary("BBH", 0.8125, 0.1875, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
    "aligned_spins" => binary("BBH", 0.625, 0.375, (0.0, 0.0, 0.75), (0.0, 0.0, 0.5)),
    "aligned_spins_reversed" =>
        binary("BBH", 0.625, 0.375, (0.0, 0.0, -0.75), (0.0, 0.0, -0.5)),
    "mixed_spins" => binary("BBH", 1.5, 0.5, (0.0, 0.0, 0.625), (0.0, 0.0, -0.75)),
    "mixed_spins_reversed" => binary("BBH", 1.5, 0.5, (0.0, 0.0, -0.625), (0.0, 0.0, 0.75)),
    "mixed_spins_swapped" => binary("BBH", 0.5, 1.5, (0.0, 0.0, -0.75), (0.0, 0.0, 0.625)),
    "precessing" => binary("BBH", 0.625, 0.375, (0.25, 0.5, 0.5), (-0.5, 0.25, 0.5)),
    "precessing_reversed" =>
        binary("BBH", 0.625, 0.375, (-0.25, -0.5, -0.5), (0.5, -0.25, -0.5)),
    "precessing_rotated" =>
        binary("BBH", 0.625, 0.375, (0.5, 0.25, 0.5), (0.5, -0.5, 0.25); R=rotated),
    "precessing_unequal" =>
        binary("BBH", 0.8125, 0.1875, (0.5, -0.25, 0.125), (0.0, 0.75, -0.5)),
    "bhns" => binary("BHNS", 0.75, 0.25, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0); Λ₂=512.0),
    "nsns_equal_mass" =>
        binary("NSNS", 0.5, 0.5, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0); Λ₁=384.0, Λ₂=384.0),
    "nsns_unequal_mass" => binary(
        "NSNS", 0.5625, 0.4375, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0); Λ₁=256.0, Λ₂=640.0
    ),
    "nsns_aligned_spins" => binary(
        "NSNS",
        0.5625,
        0.4375,
        (0.0, 0.0, 0.125),
        (0.0, 0.0, -0.0625);
        Λ₁=256.0,
        Λ₂=640.0,
    ),
]
const opposite = Dict(
    "aligned_spins" => "aligned_spins_reversed",
    "aligned_spins_reversed" => "aligned_spins",
    "mixed_spins" => "mixed_spins_reversed",
    "mixed_spins_reversed" => "mixed_spins",
    "precessing" => "precessing_reversed",
    "precessing_reversed" => "precessing",
)
isblackholes(parameters) = parameters.kind == "BBH"
function isaligned(parameters)
    return all(iszero, parameters.χ⃗₁[1:2]) &&
           all(iszero, parameters.χ⃗₂[1:2]) &&
           parameters.R == identity_rotor
end
isnonspinning(parameters) = all(iszero, parameters.χ⃗₁) && all(iszero, parameters.χ⃗₂)

const speeds = (0.25, 0.375)
# To keep the files under about 1.5 MB, the modes are stored at the faster speed alone,
# where the terms of high order are largest, and in Float64 alone.  Their BigFloat values
# are computed and checked all the same.
const mode_speeds = (0.375,)
const mode_types = (Float64,)

# The old code accepts any half-integer order, but it doesn't have any term beyond 6PN, and
# its modes don't have any beyond 4PN in `h` and 3PN in `Ψ_M`.  The modes are stored at
# the orders that change them, and `check_values` checks that they don't change beyond.
const pn_orders = 0:(1 // 2):6
const h_pn_orders = 0:(1 // 2):4
const Ψ_M_pn_orders = 0:(1 // 2):3
const ℓₘₐₓ = 8
const h_modes = [(ℓ, m) for ℓ ∈ 2:ℓₘₐₓ for m ∈ (-ℓ):ℓ]
const Ψ_M_modes = [(ℓ, m) for ℓ ∈ 0:ℓₘₐₓ for m ∈ (-ℓ):ℓ]

function old_binary(::Type{T}, parameters, v, pn_order) where {T}
    (; kind, M₁, M₂, χ⃗₁, χ⃗₂, R, Λ₁, Λ₂) = parameters
    common = (;
        M₁=T(M₁),
        M₂=T(M₂),
        χ⃗₁=T[χ⃗₁...],
        χ⃗₂=T[χ⃗₂...],
        R=Rotor(T.(R)...),
        v=T(v),
        Φ=zero(T),
        PNOrder=pn_order,
    )
    kind == "BBH" && return BBH(; common...)
    kind == "BHNS" && return BHNS(; common..., Λ₂=T(Λ₂))
    return NSNS(; common..., Λ₁=T(Λ₁), Λ₂=T(Λ₂))
end

# Each function below returns the values at one order as pairs of a key and a real
# number.  A key `"table.leaf"` is written as the array `leaf` of the table `table`.
components(key, z::Complex) = [key * ".real" => real(z), key * ".imag" => imag(z)]
components(key, v⃗) = [key * ".x" => v⃗[1], key * ".y" => v⃗[2], key * ".z" => v⃗[3]]
vector(q) = PostNewtonian.components(q)[2:4]

function old_dynamics(::Type{T}, parameters, v, pn_order) where {T}
    b = old_binary(T, parameters, v, pn_order)
    M = b.state[1] + b.state[2]
    γ, γˡⁿ = γₚₙ(b), γₚₙ(b, M)
    values = [
        "binding_energy" => 𝓔(b),
        "gw_energy_flux" => 𝓕(b),
        "inverse_separation" => γ,
        "separation" => PostNewtonian.r(b),
        "inverse_separation_with_logarithm" => γˡⁿ,
        "separation_with_logarithm" => PostNewtonian.r(b, M),
    ]
    isblackholes(parameters) || return values
    Ṡ₁, Ṁ₁, Ṡ₂, Ṁ₂ = tidal_heating(b)
    return [
        values
        components("orbital_precession_rate", vector(Ω⃗ₚ(b)))
        components("spin1_precession_rate", vector(Ω⃗ᵪ₁(b)))
        components("spin2_precession_rate", vector(Ω⃗ᵪ₂(b)))
        "horizon1_spin_rate" => Ṡ₁
        "horizon1_mass_rate" => Ṁ₁
        "horizon2_spin_rate" => Ṡ₂
        "horizon2_mass_rate" => Ṁ₂
    ]
end

# The right-hand sides of the old schemes, which fill `u̇` in the order of the state of a
# `BBH`, the order of the fields of the rewrite's `Quasispherical`.  They differ only in the
# rate of `v`, which `check_tangents` checks, so TaylorT4 and TaylorT5 store only that rate.
const old_schemes = (
    "TaylorT1" => TaylorT1!, "TaylorT4" => TaylorT4!, "TaylorT5" => TaylorT5!
)
const state_names = (
    "M₁", "M₂", "χ₁ˣ", "χ₁ʸ", "χ₁ᶻ", "χ₂ˣ", "χ₂ʸ", "χ₂ᶻ", "Rʷ", "Rˣ", "Rʸ", "Rᶻ", "v", "Φ"
)
# The old `truncated_series_ratio`, which TaylorT4 and TaylorT5 call, holds its terms in an
# `MVector`, which cannot hold a `BigFloat`.  This method is its body with a `Vector`, for
# `BigFloat` alone; `check_tangents` checks it against the old method in `Float64`.
function PostNewtonian.truncated_series_ratio(
    a::NTuple{N1,BigFloat}, b::NTuple{N2,BigFloat}
) where {N1,N2}
    return ratio_in_vector(a, b)
end
function ratio_in_vector(a::NTuple{N1,T}, b::NTuple{N2,T}) where {N1,N2,T}
    N = max(N1, N2)
    N1 == 0 && return zero(T)
    b⁻¹ = Vector{T}(undef, N)
    b⁻¹[0 + 1] = inv(b[0 + 1])
    for i ∈ 0:(N - 2)
        s = zero(T)
        for j ∈ 1:min(i + 1, N2 - 1)
            s += b[j + 1] * b⁻¹[i + 1 - j + 1]
        end
        b⁻¹[i + 1 + 1] = -b⁻¹[0 + 1] * s
    end
    a╱b = zero(T)
    for i1 ∈ 1:N1
        s = zero(T)
        for i2 ∈ 1:(N - i1 + 1)
            s += b⁻¹[i2]
        end
        a╱b += a[i1] * s
    end
    return a╱b
end

function old_tangent(::Type{T}, parameters, v, pn_order, f!) where {T}
    b = old_binary(T, parameters, v, pn_order)
    u̇ = zeros(T, length(b.state))  # A static vector cannot hold a `BigFloat`.
    f!(u̇, b)
    return u̇
end
function old_tangents(::Type{T}, parameters, v, pn_order) where {T}
    (name, f!), others = old_schemes[1], old_schemes[2:end]
    u̇ = old_tangent(T, parameters, v, pn_order, f!)
    return [
        [name * "." * key => x for (key, x) ∈ zip(state_names, u̇)]
        [
            name * ".v" => old_tangent(T, parameters, v, pn_order, f!)[13] for
            (name, f!) ∈ others
        ]
    ]
end

# `h!` and `Ψ_M!` fill the modes from `(ℓₘᵢₙ, -ℓₘᵢₙ)` through `(ℓₘₐₓ, ℓₘₐₓ)`, with `m`
# varying fastest.
mode_key(name, (ℓ, m)) = "$name[$ℓ, $m]"
function old_h(::Type{T}, parameters, v, pn_order) where {T}
    h = zeros(Complex{T}, length(h_modes))
    h!(h, old_binary(T, parameters, v, pn_order); ℓₘᵢₙ=2, ℓₘₐₓ)
    return reduce(vcat, [components(mode_key("h", ℓm), x) for (ℓm, x) ∈ zip(h_modes, h)])
end
function old_Ψ_M(::Type{T}, parameters, v, pn_order) where {T}
    Ψ = zeros(Complex{T}, length(Ψ_M_modes))
    Ψ_M!(Ψ, old_binary(T, parameters, v, pn_order); ℓₘᵢₙ=0, ℓₘₐₓ)
    return reduce(
        vcat, [components(mode_key("Ψ_M", ℓm), x) for (ℓm, x) ∈ zip(Ψ_M_modes, Ψ)]
    )
end

# The quantities that do not depend on the order; the old `fISCO` and `ΩISCO` depend only
# on the masses, the estimate of the time to merger is Newtonian, and the thresholds of the
# up–down instability of Gerosa et al. (2015b) are orbital angular frequencies, converted
# from separations at the Newtonian order and clamped to `[0, 1/M]`.
function old_constants(::Type{T}, parameters, v) where {T}
    b = old_binary(T, parameters, v, PostNewtonian.max_pn_order)
    Ω₊, Ω₋ = up_down_instability(b)
    return [
        "isco_gw_frequency" => fISCO(b),
        "isco_angular_frequency" => ΩISCO(b),
        "estimated_time_to_merger" => estimated_time_to_merger(b),
        "up_down_instability.lower" => Ω₊,
        "up_down_instability.upper" => Ω₋,
    ]
end

# The three old right-hand sides must agree, exactly, in every rate but that of `v`, and the
# state of the old `BBH` must have the order of `state_names`.
function check_tangents(name, parameters, v)
    b = old_binary(Float64, parameters, v, 0)
    symbols = replace.(string.(PostNewtonian.symbols(typeof(b))), "⃗" => "")
    check(Tuple(symbols) == state_names, "The old state has the fields `$symbols`.")
    for pn_order ∈ pn_orders
        b = old_binary(Float64, parameters, v, pn_order)
        n, d = PostNewtonian.v̇_numerator_coeffs(b), PostNewtonian.v̇_denominator_coeffs(b)
        check(
            agree(
                ratio_in_vector(n, d), PostNewtonian.truncated_series_ratio(n, d), 0.0, 8
            ),
            "$name: the ratio in a `Vector` differs from the old one at $pn_order.",
        )
    end
    for T ∈ (Float64, BigFloat), pn_order ∈ pn_orders
        u̇₁, u̇₄, u̇₅ = (old_tangent(T, parameters, v, pn_order, f!) for (_, f!) ∈ old_schemes)
        check(
            u̇₁[[1:12; 14]] == u̇₄[[1:12; 14]] == u̇₅[[1:12; 14]],
            "$name: the old tangents differ in a rate but that of `v` at $pn_order.",
        )
    end
end

function check(condition, message)
    return condition || error("\n" * message)
end

# Two values agree to `n` roundings if they differ by at most `n` roundings of either
# value, or of the largest value of the quantity, for a component that is small because
# of a cancellation.
function agree(a, b, scale, n)
    return abs(a - b) ≤ n * max(eps(abs(a)), eps(abs(b)), eps(scale))
end
function family(key)
    startswith(key, "h[") && return "h"
    startswith(key, "Ψ_M[") && return "Ψ_M"
    return first(split(key, '.'))
end
function scale_of(values)
    largest = Dict{String,Any}()
    for (key, x) ∈ values
        largest[family(key)] = max(get(largest, family(key), zero(abs(x))), abs(x))
    end
    return [largest[family(key)] for (key, _) ∈ values]
end

# The values must not change beyond the last stored order; the Float64 values must agree
# with the BigFloat values to a few roundings; and the BigFloat values must not change with
# the precision, which would reveal a Float64 constant inside the old formulas.
function check_values(name, quantity, parameters, v, orders)
    last = quantity(Float64, parameters, v, orders[end])
    atmax = quantity(Float64, parameters, v, PostNewtonian.max_pn_order)
    check(last == atmax, "$name at v = $v changes beyond $(orders[end])PN.")
    for pn_order ∈ orders
        a = quantity(Float64, parameters, v, pn_order)
        b = quantity(BigFloat, parameters, v, pn_order)
        c = setprecision(BigFloat, 2bigfloat_precision) do
            return quantity(BigFloat, parameters, v, pn_order)
        end
        scale = scale_of(b)
        for ((key, x), (_, y), (_, z), s) ∈ zip(a, b, c, scale)
            check(
                agree(x, y, s, 64),
                "$name: $key at v = $v and order $pn_order differs in Float64 by $(x - y).",
            )
            check(
                agree(y, z, s, 64),
                "$name: $key at v = $v and order $pn_order changes with precision.",
            )
        end
    end
end

# The same checks for the quantities that do not depend on the order, except that the ISCO
# frequency changes with the precision, because the old code computes `6^(3//2)` in
# Float64, so it is compared with Eq. (5) of Hanna et al. (2008) to a Float64 rounding.
function check_constants(name, parameters, v)
    a = old_constants(Float64, parameters, v)
    b = old_constants(BigFloat, parameters, v)
    c = setprecision(() -> old_constants(BigFloat, parameters, v), 2bigfloat_precision)
    for ((key, x), (_, y), (_, z)) ∈ zip(a, b, c)
        check(agree(x, y, y, 64), "$name: $key differs in Float64 by $(x - y).")
        startswith(key, "isco") ||
            check(agree(y, z, y, 64), "$name: $key changes with precision.")
    end
    (; M₁, M₂) = parameters
    q = min(big(M₁) / M₂, big(M₂) / M₁)
    f = (10 + q * (28 + q * (-26 + q * 8))) / (10big(π) * big(6)^(3//2) * (M₁ + M₂))
    check(abs(b[1][2] / f - 1) < 4eps(), "$name: fISCO differs from Hanna et al.")
    return check(b[2][2] == 2big(π) * b[1][2], "$name: ΩISCO is not 2π fISCO.")
end

value(values, key) = only(x for (k, x) ∈ values if k == key)
function mode(values, name, ℓ, m)
    return complex(
        value(values, mode_key(name, (ℓ, m)) * ".real"),
        value(values, mode_key(name, (ℓ, m)) * ".imag"),
    )
end

# Values at the lowest orders, with `G = c = 1`: 𝓔 = -μv²/2, 𝓕 = (32/5)ν²v¹⁰,
# γₚₙ = v², the precession of the orbit `Ω⃗ₚ = (v⁶/M³)(7Sₙ + 3δΣₙ) n̂` from Eq. (4.4) of
# Bohé et al. (2012), that of the first spin `Ω⃗ᵪ₁ = (v⁵/M)(3/4 + ν/2 - 3δ/4) ℓ̂` from
# Eq. (4.5), the old `h[2, 2]` = 2νv²√(16π/5), which is the opposite of the new package's
# `h[2, 2]` divided by `M`, and for black holes without spins, Alvi's rate of absorption
# of mass at the order where it begins, Ṁ₁ = (32/5)ν²v¹⁸(M₁/M)⁴.
function check_newtonian(name, parameters, v)
    (; M₁, M₂, χ⃗₁, χ⃗₂) = parameters
    M = big(M₁) + M₂
    μ = M₁ * M₂ / M
    ν = μ / M
    δ = (M₁ - M₂) / M
    v = big(v)
    q = old_dynamics(BigFloat, parameters, v, 0)
    check(value(q, "binding_energy") ≈ -μ * v^2 / 2, "$name: 𝓔 at 0PN is wrong.")
    check(value(q, "gw_energy_flux") ≈ 32 * ν^2 * v^10 / 5, "$name: 𝓕 at 0PN is wrong.")
    check(value(q, "inverse_separation") ≈ v^2, "$name: γₚₙ at 0PN is wrong.")
    check(value(q, "separation") ≈ M / v^2, "$name: r at 0PN is wrong.")
    for pn_order ∈ pn_orders
        q = old_dynamics(Float64, parameters, Float64(v), pn_order)
        check(value(q, "binding_energy") < 0, "$name: 𝓔 at $pn_order is not negative.")
        check(value(q, "gw_energy_flux") > 0, "$name: 𝓕 at $pn_order is not positive.")
        check(value(q, "inverse_separation") > 0, "$name: γₚₙ at $pn_order ≤ 0.")
    end
    isblackholes(parameters) || return nothing
    q = old_dynamics(BigFloat, parameters, v, 0)
    b = old_binary(BigFloat, parameters, v, 0)
    n̂, ℓ̂ = vector(PostNewtonian.n̂(b)), vector(PostNewtonian.ℓ̂(b))
    S⃗ = M₁^2 .* big.(χ⃗₁) .+ M₂^2 .* big.(χ⃗₂)
    Σ⃗ = M .* (M₂ .* big.(χ⃗₂) .- M₁ .* big.(χ⃗₁))
    Sₙ, Σₙ = sum(S⃗ .* n̂), sum(Σ⃗ .* n̂)
    Ω⃗ₚ = (v^6 / M^3) * (7Sₙ + 3δ * Σₙ) .* n̂
    Ω⃗ᵪ₁ = (v^5 / M) * (3//4 + ν / 2 - 3δ / 4) .* ℓ̂
    for (i, x) ∈ enumerate("xyz")
        check(
            agree(value(q, "orbital_precession_rate.$x"), Ω⃗ₚ[i], v^7, 8),
            "$name: Ω⃗ₚ at 0PN is wrong.",
        )
        check(
            agree(value(q, "spin1_precession_rate.$x"), Ω⃗ᵪ₁[i], v^5, 8),
            "$name: Ω⃗ᵪ₁ at 0PN is wrong.",
        )
    end
    h = old_h(BigFloat, parameters, v, 0)
    check(
        mode(h, "h", 2, 2) ≈ 2ν * v^2 * √(16big(π) / 5), "$name: h[2, 2] at 0PN is wrong."
    )
    if isnonspinning(parameters)
        q = old_dynamics(BigFloat, parameters, v, 4)
        Ṁ₁ = 32 * ν^2 * v^18 * (M₁ / M)^4 / 5
        check(value(q, "horizon1_mass_rate") ≈ Ṁ₁, "$name: Ṁ₁ at 4PN is wrong.")
        check(value(q, "horizon1_spin_rate") ≈ Ṁ₁ * M / v^3, "$name: Ṡ₁ at 4PN is wrong.")
    end
end

# Relations between the quantities, which hold to rounding in the old code:
#   - For black holes without spins, the (0,0) mode of `Ψ_M`, less its constant `-M`, is
#     `-2√π 𝓔` through 3PN, the last order of that mode.
#   - When the spins don't have components in the orbital plane, `h[ℓ, -m]` is
#     `(-1)^ℓ conj(h[ℓ, m])`, which the old code imposes before its terms that are
#     antisymmetric in that sense, and those are zero.  At every binary, `Ψ_M[ℓ, -m]` is
#     `(-1)^m conj(Ψ_M[ℓ, m])`.
function check_relations(name, parameters, v)
    for pn_order ∈ Ψ_M_pn_orders
        Ψ = old_Ψ_M(BigFloat, parameters, v, pn_order)
        for (ℓ, m) ∈ Ψ_M_modes
            check(
                mode(Ψ, "Ψ_M", ℓ, -m) == (-1)^m * conj(mode(Ψ, "Ψ_M", ℓ, m)),
                "$name: Ψ_M[$ℓ, -$m] is not (-1)^m conj(Ψ_M[$ℓ, $m]).",
            )
        end
        isnonspinning(parameters) || continue
        q = old_dynamics(BigFloat, parameters, v, pn_order)
        M = big(parameters.M₁) + parameters.M₂
        check(
            mode(Ψ, "Ψ_M", 0, 0) + M ≈ -2√big(π) * value(q, "binding_energy"),
            "$name: Ψ_M[0, 0] + M is not -2√π 𝓔 at order $pn_order.",
        )
    end
    isaligned(parameters) || return nothing
    for pn_order ∈ h_pn_orders
        h = old_h(BigFloat, parameters, v, pn_order)
        for (ℓ, m) ∈ h_modes
            check(
                mode(h, "h", ℓ, -m) == (-1)^ℓ * conj(mode(h, "h", ℓ, m)),
                "$name: h[$ℓ, -$m] is not (-1)^ℓ conj(h[$ℓ, $m]).",
            )
        end
    end
end

# Relations between binaries:
#   - `precessing_rotated` is `precessing` in a rotated frame, so its scalars and its modes
#     in the co-orbital frame are the same, and its vectors are rotated: their components
#     (x, y, z) are the components (z, x, y) of those of `precessing`.
#   - `mixed_spins_swapped` is `mixed_spins` with its bodies exchanged, which turns the
#     binary by π about ℓ̂.  Its scalars and its thresholds are the same, its rates of
#     absorption and of precession of the spins are exchanged, and each of its modes is
#     `(-1)^m` times the same mode of `mixed_spins`.
function check_partners(v)
    parameters = Dict(binaries)
    for pn_order ∈ pn_orders
        a = old_dynamics(BigFloat, parameters["precessing"], v, pn_order)
        b = old_dynamics(BigFloat, parameters["precessing_rotated"], v, pn_order)
        for ((key, x), s) ∈ zip(a, scale_of(a))
            y = if endswith(key, ".x")
                value(b, family(key) * ".y")
            elseif endswith(key, ".y")
                value(b, family(key) * ".z")
            elseif endswith(key, ".z")
                value(b, family(key) * ".x")
            else
                value(b, key)
            end
            check(agree(x, y, s, 64), "precessing_rotated: $key at $pn_order.")
        end
        a = old_dynamics(BigFloat, parameters["mixed_spins"], v, pn_order)
        b = old_dynamics(BigFloat, parameters["mixed_spins_swapped"], v, pn_order)
        exchange(k) = replace(k, "1" => "2", "2" => "1")
        for ((key, x), s) ∈ zip(a, scale_of(a))
            check(agree(x, value(b, exchange(key)), s, 64), "mixed_spins_swapped: $key.")
        end
    end
    for (orders, quantity, name, modes) ∈
        ((h_pn_orders, old_h, "h", h_modes), (Ψ_M_pn_orders, old_Ψ_M, "Ψ_M", Ψ_M_modes))
        for pn_order ∈ orders
            a = quantity(BigFloat, parameters["precessing"], v, pn_order)
            b = quantity(BigFloat, parameters["precessing_rotated"], v, pn_order)
            for ((key, x), (_, y), s) ∈ zip(a, b, scale_of(a))
                check(agree(x, y, s, 64), "precessing_rotated: $key at $pn_order.")
            end
            a = quantity(BigFloat, parameters["mixed_spins"], v, pn_order)
            b = quantity(BigFloat, parameters["mixed_spins_swapped"], v, pn_order)
            scale = maximum(abs, last.(a))
            for (ℓ, m) ∈ modes
                x, y = mode(a, name, ℓ, m), (-1)^m * mode(b, name, ℓ, m)
                check(
                    abs(x - y) ≤ 64eps(scale),
                    "mixed_spins_swapped: $name[$ℓ, $m] at $pn_order.",
                )
            end
        end
    end
    a = old_constants(BigFloat, parameters["mixed_spins"], v)
    b = old_constants(BigFloat, parameters["mixed_spins_swapped"], v)
    check(a == b, "mixed_spins_swapped: the constants differ.")
    # Eq. (2) of Gerosa et al. (2015b), with `q = M₂/M₁ ≤ 1`, gives the separations
    # `r± = M (√χ₁ ± √(q χ₂))⁴ / (1 - q)²` for a binary whose heavier body's spin is up
    # and lighter body's down; with `Ω = √(M/r³)`, these are the thresholds.
    M, q, χ₁, χ₂ = big(2), big(1) / 3, big(0.625), big(0.75)
    r₊, r₋ = (M * (√χ₁ + s * √(q * χ₂))^4 / (1 - q)^2 for s ∈ (1, -1))
    Ω₊, Ω₋ = min(√(M / r₊^3), 1 / M), min(√(M / r₋^3), 1 / M)
    check(value(a, "up_down_instability.lower") ≈ Ω₊, "mixed_spins: Ω₊ is wrong.")
    return check(value(a, "up_down_instability.upper") ≈ Ω₋, "mixed_spins: Ω₋ is wrong.")
end

# The values of `present_package.toml` that this file stores again must be the same
# strings.
function check_stage4(dynamics, modes)
    path = joinpath(@__DIR__, "present_package.toml")
    isfile(path) ||
        (println("No `present_package.toml` beside this file to check."); return nothing)
    stage4 = TOML.parsefile(path)
    compared = 0
    for old ∈ stage4["evaluations"]
        for new ∈ dynamics["evaluations"]
            (new["binary"], new["v"]) == (old["binary"], old["v"]) || continue
            for T ∈ ("Float64", "BigFloat"), key ∈ ("binding_energy", "gw_energy_flux")
                check(
                    new[T][key] == old[T][key], "Stage 4 differs: $key of $(old["binary"])."
                )
                compared += 1
            end
        end
        for new ∈ modes["evaluations"]
            (new["binary"], new["v"]) == (old["binary"], old["v"]) || continue
            for T ∈ string.(mode_types), part ∈ ("real", "imag")
                n = length(new[T]["h[2, 2]"][part])
                check(
                    new[T]["h[2, 2]"][part] == old[T]["h22_$part"][1:n],
                    "Stage 4 differs: h22 of $(old["binary"]).",
                )
                compared += 1
            end
        end
    end
    return println(
        "$compared arrays shared with `present_package.toml` are the same strings."
    )
end

function toml_array(io, key, strings, orders)
    println(io, isascii(key) ? key : "\"$key\"", " = [")
    for (pn_order, s) ∈ zip(orders, strings)
        println(io, "    \"", s, "\",  # ", float(pn_order), "PN")
    end
    return println(io, "]")
end

# A key of the form `"table.leaf"` is written as the array `leaf` of a table
# `[evaluations.T."table"]`, after the arrays of the table `[evaluations.T]`.
function write_values(io, ::Type{T}, quantities, orders) where {T}
    values = [quantities(T, pn_order) for pn_order ∈ orders]
    keys = first.(values[1])
    tables = unique(first(split(k, '.')) for k ∈ keys if occursin('.', k))
    for (i, key) ∈ enumerate(keys)
        occursin('.', key) && continue
        toml_array(io, key, [string(last(x[i])) for x ∈ values], orders)
    end
    for table ∈ tables
        println(io)
        println(io, "[evaluations.", T, ".\"", table, "\"]")
        for (i, key) ∈ enumerate(keys)
            startswith(key, table * ".") || continue
            leaf = split(key, '.')[2]
            toml_array(io, leaf, [string(last(x[i])) for x ∈ values], orders)
        end
    end
end

function write_metadata(io, orders)
    println(io, "[metadata]")
    println(io, "commit = \"", commit, "\"")
    println(io, "package_version = \"", pkgversion(PostNewtonian), "\"")
    println(io, "julia_version = \"", VERSION, "\"")
    println(io, "date = \"", Libc.strftime("%Y-%m-%d", time()), "\"")
    println(io, "bigfloat_precision = ", bigfloat_precision)
    for (key, o) ∈ orders
        println(io, isascii(key) ? key : "\"$key\"", " = ", collect(float.(o)))
    end
end

function write_binaries(io, names)
    for (name, parameters) ∈ binaries
        name ∈ names || continue
        println(io)
        println(io, "[binaries.", name, "]")
        println(io, "kind = \"", parameters.kind, "\"")
        for key ∈ (:M₁, :M₂, :χ⃗₁, :χ⃗₂, :R, :Λ₁, :Λ₂)
            x = getfield(parameters, key)
            println(io, "\"", key, "\" = ", x isa Tuple ? collect(x) : x)
        end
        haskey(opposite, name) && println(io, "opposite = \"", opposite[name], "\"")
    end
end

const common_header = """
# Each binary is a `BBH`, `BHNS`, or `NSNS` of the old package with `G = c = 1` and
# `Φ = 0`.  Its masses, its spins `χ⃗₁` and `χ⃗₂` in the inertial frame, the rotor `R` that
# takes that frame to the frame of the binary, `(n̂, λ̂, ℓ̂)`, written as `(w, x, y, z)`,
# and its tidal deformabilities `Λ₁` and `Λ₂` are in `[binaries]`, and every number there is
# dyadic.  With `R = (1, 0, 0, 0)`, `n̂ = x̂`, `λ̂ = ŷ`, and `ℓ̂ = ẑ`.  The binary named by
# `opposite` has the spins reversed, so the part of a quantity that is odd in the spins is
# half the difference of the two.  `precessing_rotated` is `precessing` in a frame rotated
# by 120° about `(1, 1, 1)`, and `mixed_spins_swapped` is `mixed_spins` with its bodies
# exchanged.  The old code sets `κ = λ = 1` for every body, neutron stars included.
#
# Each array has one value for each PN order in the list of `metadata` named beside it;
# the value at an order is the sum of every term through that order.  Values are decimal
# strings, which `parse(Float64, s)` reads back exactly from the `Float64` tables and
# `parse(BigFloat, s; precision=256)` from the `BigFloat` tables.  The `BigFloat` values
# were computed in that precision, from the same dyadic inputs, and they agree with a
# computation in 512 bits to within 64 roundings.
"""

const dynamics_header =
    """
# The values of the scalars and vectors of the dynamics from PostNewtonian.jl at commit
# 1a6071dd (version 0.10.10), written by `generate_stage5.jl`, at the top of which are the
# commands that rerun it, and the deliberate differences between these values and the
# rewrite's.
#
""" *
    common_header *
    """
#
# What each value is, in the rewrite's terms.  Every vector is given by its components in
# the inertial frame, as the tables `x`, `y`, and `z`.
#   binding_energy      `𝓔(pnsystem)` = -(μv²/2)(1 + …), the rewrite's `ℰ`.
#   gw_energy_flux      `𝓕(pnsystem)` = (32/5)ν²v¹⁰(1 + …), the rewrite's `ℱ`, without
#                       the energy absorbed by the horizons.  For the first six binaries,
#                       these and `binding_energy` are those of `present_package.toml`.
#   inverse_separation  `γₚₙ(pnsystem)` = M/r, Eq. (4.3) of Bohé et al. (2012) with the
#                       old default `r₀′ = 0`, which drops the term `-(22/3)ν ln(r/r₀′)`
#                       of its 3PN coefficient.
#   separation          `r(pnsystem)` = M/γₚₙ, with the same default.
#   inverse_separation_with_logarithm, separation_with_logarithm
#                       The same with `r₀′ = M`, for which the old code keeps the term
#                       `-(22/3)ν ln(r/M)` from 3PN on and solves for `γₚₙ` by Newton's
#                       method.
#   orbital_precession_rate
#                       `Ω⃗ₚ(pnsystem)` = ϖ n̂, the angular velocity of `ℓ̂` apart from the
#                       orbital rotation, so that `dℓ̂/dt = Ω⃗ₚ × ℓ̂`; ϖ = γₚₙ aₗ / v³
#                       from Eqs. (4.3) and (4.4) of Bohé et al. (2012), each factor
#                       truncated at the order before they are multiplied, plus the
#                       spin–spin term of Racine (2008) with `r = M/v²`, placed at
#                       0.5PN.
#   spin1_precession_rate, spin2_precession_rate
#                       `Ω⃗ᵪ₁(pnsystem)` and `Ω⃗ᵪ₂(pnsystem)`, so that
#                       `dχ⃗₁/dt = Ω⃗ᵪ₁ × χ⃗₁`: Eq. (4.5) of Bohé et al. (2012), the
#                       spin–spin term of Kidder (1995), and the quadrupole–monopole
#                       term of Racine (2008).
#   horizon1_spin_rate, horizon1_mass_rate, horizon2_spin_rate, horizon2_mass_rate
#                       `(Ṡ₁, Ṁ₁, Ṡ₂, Ṁ₂) = tidal_heating(pnsystem)`, the rates of change
#                       of the magnitude of each spin `S = χM²` and of each mass from
#                       Eq. (21) of Alvi (2001).  `Ṁ` is placed at 2.5PN beyond `𝓕`, so
#                       it is zero below 2.5PN, and its term in `ϕ̇` begins at 4PN.  `Ṡ` is
#                       not placed: its term in `Ωₕ` is present from 0PN, and its term in
#                       `ϕ̇` begins at 1.5PN.  These, and the rates of precession, are
#                       stored only for black holes.
#   isco_gw_frequency   `fISCO(pnsystem)`, Eq. (5) of Hanna et al. (2008), a frequency of
#                       the waves.  The `BigFloat` value has the rounding of `6^(3//2)` in
#                       Float64, so it is good only to about `1e-16`.
#   isco_angular_frequency
#                       `ΩISCO(pnsystem)` = 2π fISCO, twice the rewrite's `Ω_ISCO`.
#   estimated_time_to_merger
#                       `estimated_time_to_merger(pnsystem)` = 5M/(256νv⁸).
#   up_down_instability `up_down_instability(pnsystem)`: the orbital angular frequencies
#                       `lower` = Ω₊ and `upper` = Ω₋ between which a binary is unstable,
#                       from the separations of Eq. (2) of Gerosa et al. (2015b) with
#                       `Ω = √(M/r³)`, clamped to `[0, 1/M]`; both are `1/M` for a binary
#                       that is not unstable.
# The last four do not depend on the order, so each is a single value.
"""

const modes_header =
    """
# The modes of the strain and of the supermomentum from PostNewtonian.jl at commit 1a6071dd
# (version 0.10.10), written by `generate_stage5.jl`, at the top of which are the commands
# that rerun it, and the deliberate differences between these values and the rewrite's.
#
""" *
    common_header *
    """
#
# The modes are stored for the binaries of black holes, at one speed, and only in Float64,
# to keep the file small; this file doesn't have `BigFloat` tables.  The old code doesn't
# have a term in `h` beyond 4PN or in `Ψ_M` beyond 3PN, so the orders stop there.  Each
# mode is a table with the arrays `real` and `imag`.
#   h[ℓ, m]    the mode of `h!` with `ℓₘᵢₙ = 2` and `ℓₘₐₓ = 8`, in the co-orbital frame
#              `(n̂, λ̂, ℓ̂)`, without any phase factor, normalized as r h / M, and with the
#              sign of Blanchet's basis (issue #106), so the rewrite's `h[ℓ, m]`, which is
#              r h in the SXS convention, is `-M` times it.  `h[2, 2]` is the `h22` of
#              `present_package.toml`.
#   Ψ_M[ℓ, m]  the mode of `Ψ_M!` with `ℓₘᵢₙ = 0` and `ℓₘₐₓ = 8`, from Appendix A of
#              Mitman et al. (2022), in the same frame, with `G = c = 1` and not divided by
#              `M`.  The old `Ψ_M[0, 0]` begins with the constant `-M`; subtract it before
#              comparing, because the rewrite's constant is `√(4π)` times a mass.
#              For a binary without spins, `Ψ_M[0, 0] + M = -2√π 𝓔` through 3PN.
"""

const tangents_header =
    """
# The tangents of the TaylorT schemes from PostNewtonian.jl at commit 1a6071dd (version
# 0.10.10), written by `generate_stage5.jl`, at the top of which are the commands that rerun
# it, and the deliberate differences between these values and the rewrite's.
#
""" *
    common_header *
    """
#
# The tangents are stored for the binaries of black holes, at the speeds and orders of
# `present_package_dynamics.toml`.  Each is `u̇`, the rate of change of each number of the
# old state, which has the order of the fields of the rewrite's `Quasispherical`.
#   TaylorT1   `TaylorT1!(u̇, pnsystem)`, one array for each number of the state:
#              `M₁` and `M₂` are `Ṁ₁` and `Ṁ₂` of Alvi (2001); `χ₁ˣ` to `χ₂ᶻ` are
#              `(Ṡ₁/M₁²) χ̂₁ - (2Ṁ₁/M₁) χ⃗₁ + Ω⃗ᵪ₁ × χ⃗₁` and its partner, with `χ̂₁ = ℓ̂` for a
#              body without spin; `Rʷ` to `Rᶻ` are `Ω⃗ R / 2` with `Ω⃗ = Ω⃗ₚ + Ω ℓ̂`; `v` is
#              `-(𝓕 + Ṁ₁ + Ṁ₂) / 𝓔′`; and `Φ` is `Ω`.  The quantities are those of
#              `present_package_dynamics.toml`.
#   TaylorT4   The rate `v` of `TaylorT4!`, the same ratio expanded as one series in `v`
#              and truncated at the order of the binary.  Its other rates are those of
#              TaylorT1, exactly.
#   TaylorT5   The rate `v` of `TaylorT5!`, the reciprocal of the series of the reciprocal
#              ratio, truncated in the same way, with the same other rates.
"""

function write_file(path, header, orders, names, speeds_of, types, writer)
    open(path, "w") do io
        print(io, header)
        println(io)
        write_metadata(io, orders)
        write_binaries(io, names)
        for (name, parameters) ∈ binaries, v ∈ speeds_of
            name ∈ names || continue
            println(io)
            println(io, "[[evaluations]]")
            println(io, "binary = \"", name, "\"")
            println(io, "v = ", v)
            for T ∈ types
                println(io)
                println(io, "[evaluations.", T, "]")
                writer(io, T, parameters, v)
            end
        end
    end
    TOML.parsefile(path)  # It must parse.
    return path
end

function write_files(directory)
    return setprecision(BigFloat, bigfloat_precision) do
        names = first.(binaries)
        black_holes = [name for (name, p) ∈ binaries if isblackholes(p)]
        for (name, parameters) ∈ binaries, v ∈ speeds
            check_newtonian(name, parameters, v)
            check_values(name, old_dynamics, parameters, v, pn_orders)
            check_constants(name, parameters, v)
        end
        for (name, parameters) ∈ binaries, v ∈ mode_speeds
            isblackholes(parameters) || continue
            check_relations(name, parameters, v)
            check_values(name, old_h, parameters, v, h_pn_orders)
            check_values(name, old_Ψ_M, parameters, v, Ψ_M_pn_orders)
        end
        foreach(check_partners, speeds)
        dynamics = write_file(
            joinpath(directory, "present_package_dynamics.toml"),
            dynamics_header,
            ["pn_orders" => pn_orders],
            names,
            speeds,
            (Float64, BigFloat),
            function (io, T, parameters, v)
                constants = old_constants(T, parameters, v)
                for (key, x) ∈ constants
                    occursin('.', key) || println(io, key, " = \"", x, "\"")
                end
                write_values(io, T, (T, o) -> old_dynamics(T, parameters, v, o), pn_orders)
                println(io)
                println(io, "[evaluations.", T, ".up_down_instability]")
                println(
                    io, "lower = \"", value(constants, "up_down_instability.lower"), "\""
                )
                return println(
                    io, "upper = \"", value(constants, "up_down_instability.upper"), "\""
                )
            end,
        )
        modes = write_file(
            joinpath(directory, "present_package_modes.toml"),
            modes_header,
            ["h_pn_orders" => h_pn_orders, "Ψ_M_pn_orders" => Ψ_M_pn_orders],
            black_holes,
            mode_speeds,
            mode_types,
            function (io, T, parameters, v)
                write_values(io, T, (T, o) -> old_h(T, parameters, v, o), h_pn_orders)
                return write_values(
                    io, T, (T, o) -> old_Ψ_M(T, parameters, v, o), Ψ_M_pn_orders
                )
            end,
        )
        for (name, parameters) ∈ binaries, v ∈ speeds
            isblackholes(parameters) || continue
            check_tangents(name, parameters, v)
            check_values(name, old_tangents, parameters, v, pn_orders)
        end
        tangents = write_file(
            joinpath(directory, "present_package_tangents.toml"),
            tangents_header,
            ["pn_orders" => pn_orders],
            black_holes,
            speeds,
            (Float64, BigFloat),
            (io, T, parameters, v) ->
                write_values(io, T, (T, o) -> old_tangents(T, parameters, v, o), pn_orders),
        )
        check_stage4(TOML.parsefile(dynamics), TOML.parsefile(modes))
        return dynamics, modes, tangents
    end
end

foreach(println, write_files(@__DIR__))
