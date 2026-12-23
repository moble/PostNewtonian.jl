# Write `present_package.toml` beside this file: the values of `𝓔`, `𝓕`, and the (2,2) mode
# that the package computed at commit 1a6071dd, before the rewrite, for the test that
# compares the rewrite with them.  The old code has the name and UUID of the new, so it
# runs in a scratch environment that develops a copy of it.  From the root of the
# repository, with `W` set to a new empty directory, the commands are these:
#     mkdir $W/PostNewtonianOld
#     git archive 1a6071dd src ext Project.toml | tar -x -C $W/PostNewtonianOld
#     julia +1.12 --project=$W/env \
#         -e 'using Pkg; Pkg.develop(path=ARGS[1]); Pkg.add("TOML")' $W/PostNewtonianOld
#     julia +1.12 --project=$W/env test/reference_values/generate.jl

using PostNewtonian: PostNewtonian, BBH, 𝓔, 𝓕, h!
using TOML: TOML

pkgversion(PostNewtonian) == v"0.10.10" && isdefined(PostNewtonian, :PNSystem) || error(
    "\nThis script needs PostNewtonian as it was at" *
    "\ncommit 1a6071dd, which is version 0.10.10." *
    "\nGot version `$(pkgversion(PostNewtonian))` from" *
    "\n`$(pkgdir(PostNewtonian))`.",
)

const commit = "1a6071dd33ea68b9032058b0506c34624a3736e2"
const bigfloat_precision = 256

# Every input is a dyadic rational, so it is the same number in every type of float.
const binaries = [
    "equal_mass_nonspinning" => (M₁=0.5, M₂=0.5, χ₁ˡ=0.0, χ₂ˡ=0.0),
    "unequal_mass_nonspinning" => (M₁=0.8125, M₂=0.1875, χ₁ˡ=0.0, χ₂ˡ=0.0),
    "aligned_spins" => (M₁=0.625, M₂=0.375, χ₁ˡ=0.75, χ₂ˡ=0.5),
    "aligned_spins_reversed" => (M₁=0.625, M₂=0.375, χ₁ˡ=-0.75, χ₂ˡ=-0.5),
    "mixed_spins" => (M₁=1.5, M₂=0.5, χ₁ˡ=0.625, χ₂ˡ=-0.75),
    "mixed_spins_reversed" => (M₁=1.5, M₂=0.5, χ₁ˡ=-0.625, χ₂ˡ=0.75),
]
const opposite = Dict(
    "aligned_spins" => "aligned_spins_reversed",
    "aligned_spins_reversed" => "aligned_spins",
    "mixed_spins" => "mixed_spins_reversed",
    "mixed_spins_reversed" => "mixed_spins",
)
const speeds = (0.25, 0.375)

# The old code accepts any half-integer order, but it doesn't have any term beyond 6PN.
const pn_orders = 0:(1 // 2):6

# The old binary is built with `Φ = 0` and `R = 1`, so the orbit lies in the xy plane, the
# separation points along x̂, and the spins point along ℓ̂ = ẑ.
function old_binary(::Type{T}, parameters, v, pn_order) where {T}
    (; M₁, M₂, χ₁ˡ, χ₂ˡ) = parameters
    return BBH(;
        M₁=T(M₁),
        M₂=T(M₂),
        χ⃗₁=T[0, 0, χ₁ˡ],
        χ⃗₂=T[0, 0, χ₂ˡ],
        v=T(v),
        Φ=zero(T),
        PNOrder=pn_order,
    )
end

# `h!` fills the modes from `(ℓₘᵢₙ, -ℓₘᵢₙ)` through `(ℓₘₐₓ, ℓₘₐₓ)`; with both equal to 2,
# the (2,2) mode is the last of five.
function old_quantities(::Type{T}, parameters, v, pn_order) where {T}
    binary = old_binary(T, parameters, v, pn_order)
    h = zeros(Complex{T}, 5)
    h!(h, binary; ℓₘᵢₙ=2, ℓₘₐₓ=2)
    return (binding_energy=𝓔(binary), gw_energy_flux=𝓕(binary), h22=h[5])
end

function check(condition, message)
    return condition || error("\n" * message)
end

# The values must not change beyond 6PN; the Float64 values must agree with the BigFloat
# values to a few ulps; and the BigFloat values must not change with the precision, which
# would reveal a Float64 constant inside the old formulas.
function check_values(name, parameters, v)
    for f ∈ (q -> q.binding_energy, q -> q.gw_energy_flux, q -> q.h22)
        at6 = f(old_quantities(Float64, parameters, v, 6))
        atmax = f(old_quantities(Float64, parameters, v, PostNewtonian.max_pn_order))
        check(at6 == atmax, "$name at v = $v changes beyond 6PN.")
        for pn_order ∈ pn_orders
            a = f(old_quantities(Float64, parameters, v, pn_order))
            b = f(old_quantities(BigFloat, parameters, v, pn_order))
            c = setprecision(BigFloat, 2bigfloat_precision) do
                return f(old_quantities(BigFloat, parameters, v, pn_order))
            end
            check(
                abs(a - b) ≤ 64eps(abs(a)),
                "$name at v = $v and order $pn_order differs in Float64 by $(a - b).",
            )
            check(
                abs(b - c) ≤ 64eps(abs(b)),
                "$name at v = $v and order $pn_order changes with precision.",
            )
        end
    end
end

# Newtonian values with `G = c = 1`: 𝓔 = -μv²/2, 𝓕 = (32/5)ν²v¹⁰, and the old
# h₂₂ = 2νv²√(16π/5), which is the opposite of the new package's `h[2, 2]` divided by `M`.
function check_newtonian(name, parameters, v)
    (; M₁, M₂) = parameters
    M = M₁ + M₂
    μ = M₁ * M₂ / M
    ν = μ / M
    q = old_quantities(BigFloat, parameters, v, 0)
    check(q.binding_energy ≈ -μ * big(v)^2 / 2, "$name: 𝓔 at 0PN is wrong.")
    check(q.gw_energy_flux ≈ 32 * ν^2 * big(v)^10 / 5, "$name: 𝓕 at 0PN is wrong.")
    check(q.h22 ≈ 2ν * big(v)^2 * √(16big(π) / 5), "$name: h₂₂ at 0PN is wrong.")
    for pn_order ∈ pn_orders
        q = old_quantities(Float64, parameters, v, pn_order)
        check(q.binding_energy < 0, "$name: 𝓔 at order $pn_order is not negative.")
        check(q.gw_energy_flux > 0, "$name: 𝓕 at order $pn_order is not positive.")
    end
end

function toml_array(io, key, strings)
    println(io, key, " = [")
    for (pn_order, s) ∈ zip(pn_orders, strings)
        println(io, "    \"", s, "\",  # ", float(pn_order), "PN")
    end
    return println(io, "]")
end

function write_values(io, ::Type{T}, parameters, v) where {T}
    q = [old_quantities(T, parameters, v, pn_order) for pn_order ∈ pn_orders]
    toml_array(io, "binding_energy", [string(x.binding_energy) for x ∈ q])
    toml_array(io, "gw_energy_flux", [string(x.gw_energy_flux) for x ∈ q])
    toml_array(io, "h22_real", [string(real(x.h22)) for x ∈ q])
    return toml_array(io, "h22_imag", [string(imag(x.h22)) for x ∈ q])
end

const header = """
# The values of `𝓔`, `𝓕`, and the (2,2) mode of `h!` from PostNewtonian.jl at commit
# 1a6071dd (version 0.10.10), written by `generate.jl`, at the top of which are the
# commands that rerun it.
#
# Each binary is a `BBH` with `G = c = 1`, `Φ = 0`, and `R = 1`, so that `n̂ = x̂`,
# `λ̂ = ŷ`, `ℓ̂ = ẑ`, and each spin is `χ⃗ = (0, 0, χₗ)`.  Each spinning binary has a
# partner, named by `opposite`, whose spins are reversed, so the part of a quantity that is
# odd in the spins is half the difference of the two.  Each array has one value for each
# PN order in `metadata.pn_orders`; the value at an order is the sum of every term through
# that order, and the old code doesn't have any term beyond 6PN.  Values are decimal
# strings, which `parse(Float64, s)` reads back exactly from the `Float64` arrays and
# `parse(BigFloat, s; precision=256)` from the `BigFloat` arrays.  The `BigFloat` values
# were computed in that precision, from the same dyadic inputs.
#
# What each value is in the rewrite's terms:
#   binding_energy  `𝓔(pnsystem)` = -(μv²/2)(1 + …), the rewrite's `ℰ`.
#   gw_energy_flux  `𝓕(pnsystem)` = (32/5)ν²v¹⁰(1 + …), the rewrite's `ℱ`, without the
#                   energy absorbed by the horizons.
#   h22_real/imag   the (2,2) mode of `h!` in the co-orbital frame, without any phase
#                   factor, normalized as r h / M and with the sign of Blanchet's basis
#                   (issue #106), so the rewrite's `h[2, 2]`, which is r h in the SXS
#                   convention, is `-M` times it.
"""

function write_file(path)
    setprecision(BigFloat, bigfloat_precision) do
        for (name, parameters) ∈ binaries, v ∈ speeds
            check_newtonian(name, parameters, v)
            check_values(name, parameters, v)
        end
        open(path, "w") do io
            print(io, header)
            println(io)
            println(io, "[metadata]")
            println(io, "commit = \"", commit, "\"")
            println(io, "package_version = \"", pkgversion(PostNewtonian), "\"")
            println(io, "julia_version = \"", VERSION, "\"")
            println(io, "date = \"", Libc.strftime("%Y-%m-%d", time()), "\"")
            println(io, "bigfloat_precision = ", bigfloat_precision)
            println(io, "pn_orders = ", collect(float.(pn_orders)))
            for (name, parameters) ∈ binaries
                println(io)
                println(io, "[binaries.", name, "]")
                for (key, value) ∈ pairs(parameters)
                    println(io, "\"", key, "\" = ", value)
                end
                haskey(opposite, name) && println(io, "opposite = \"", opposite[name], "\"")
            end
            for (name, parameters) ∈ binaries, v ∈ speeds
                println(io)
                println(io, "[[evaluations]]")
                println(io, "binary = \"", name, "\"")
                println(io, "v = ", v)
                for T ∈ (Float64, BigFloat)
                    println(io)
                    println(io, "[evaluations.", T, "]")
                    write_values(io, T, parameters, v)
                end
            end
        end
    end
    TOML.parsefile(path)  # It must parse.
    return path
end

println(write_file(joinpath(@__DIR__, "present_package.toml")))
