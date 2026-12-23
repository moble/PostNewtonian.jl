# The orbital variables and the frame of the binary.

import Quaternionic: QuatVec, 𝐢, 𝐣, 𝐤

"""
    v(binary)

The frequency parameter: `Ω = c³ v³ / (G M)` is half the frequency of the (2,2) mode.

It does not have a formula; a state stores it.  `v` is the [`PNExpansionVariable`](@ref) of
the power 1 of `1/c`, so inside [`@pn_expansion`](@ref) it is counted as `v/c`.  It is
defined from the (2,2) mode, and not from the orbital frequency, because the results at 4PN
are expressed in the frequency of that mode [Trestini2025](@cite); the orbital frequency
differs from `Ω` at 4PN.  The name is its own ASCII spelling.
"""
@variable v::PNExpansionVariable{1}
dimension(::typeof(v)) = Dimensionless

"""
    x(binary)

The square of the frequency parameter, `x = v²`, which many papers use in place of `v`.

`x` is the [`PNExpansionVariable`](@ref) of the power 2 of `1/c`, so inside
[`@pn_expansion`](@ref) it is counted as `x/c²`.  Papers define it from the orbital
frequency ``ω``, as ``x = (G M ω / c^3)^{2/3}``, and here it is defined from `Ω`, which
differs from ``ω`` at 4PN; see [`v`](@ref).  The name is its own ASCII spelling.
"""
@variable x::PNExpansionVariable{2} = v^2
dimension(::typeof(x)) = Dimensionless

"""
    Φ(binary)
    Phi(binary)

The phase in which the modes are expanded.

It does not have a formula; a state stores it.  `Φ` is the variable ``ψ`` of the papers on
the modes: the (2,2) mode is a complex amplitude times ``e^{-2iψ}``, and from 2.5PN the
amplitude has a small phase of its own.  `Φ` and the orbital phase differ at 4PN, as `Ω` and
the orbital frequency do; see [`v`](@ref).  A reference module that writes ``ψ`` imports `Φ`
under that name.
"""
@variable Φ, Phi
dimension(::typeof(Φ)) = 𝐀

"""
    Ω(binary)
    Omega(binary)

Half the frequency of the (2,2) mode, `Ω = c³ v³ / (G M)`.

The orbital frequency differs from `Ω` at 4PN, because `v` is defined from the (2,2) mode;
see [`v`](@ref).
"""
@variable Ω, Omega = c^3 * v^3 / (G * M)
# An angle per time.  The formula sets 1 rad = 1, as Kepler's law does.
dimension(::typeof(Ω)) = 𝐀 / 𝐓

"""
    R(binary)

The orientation of the frame of the binary, as a `Rotor` of Quaternionic, which takes the
unit vectors x̂, ŷ, and ẑ to [`n̂`](@ref), [`λ̂`](@ref), and [`ℓ̂`](@ref).

It does not have a formula here.  A formula for it is given in the file of each state, from
what the state stores.  The name is its own ASCII spelling.
"""
@variable R
dimension(::typeof(R)) = Dimensionless

# The components of the rotor, `R = Rʷ + Rˣ 𝐢 + Rʸ 𝐣 + Rᶻ 𝐤`, which a state whose frame
# precesses stores.

"""
    Rʷ(binary)
    R_w(binary)

The scalar component of the rotor [`R`](@ref), `Rʷ = R.w`.

A state whose frame precesses stores the four components of `R` in place of the rotor, and
gives the rotor a formula from them.  On such a state, `Rʷ` is the stored number, which
equals `R.w` only up to the norm of the stored rotor, because the rotor is normalized when
it is read.
"""
@variable Rʷ, R_w = R.w
dimension(::typeof(Rʷ)) = Dimensionless

"""
    Rˣ(binary)
    R_x(binary)

The component of the rotor [`R`](@ref) along `𝐢`, `Rˣ = R.x`, as for [`Rʷ`](@ref).
"""
@variable Rˣ, R_x = R.x
dimension(::typeof(Rˣ)) = Dimensionless

"""
    Rʸ(binary)
    R_y(binary)

The component of the rotor [`R`](@ref) along `𝐣`, `Rʸ = R.y`, as for [`Rʷ`](@ref).
"""
@variable Rʸ, R_y = R.y
dimension(::typeof(Rʸ)) = Dimensionless

"""
    Rᶻ(binary)
    R_z(binary)

The component of the rotor [`R`](@ref) along `𝐤`, `Rᶻ = R.z`, as for [`Rʷ`](@ref).
"""
@variable Rᶻ, R_z = R.z
dimension(::typeof(Rᶻ)) = Dimensionless

"""
    n̂(binary)
    n_hat(binary)

The first vector of the frame of the binary, `n̂ = R x̂ R̄`, as a `QuatVec` of Quaternionic.

In the papers, `n` points from body 2 to body 1.  The angle of `n̂` in the orbital plane is
the phase [`Φ`](@ref), so `n̂` and that direction differ at 4PN, as `Φ` and the orbital
phase do.
"""
@variable n̂, n_hat = QuatVec(R * 𝐢 * conj(R))
dimension(::typeof(n̂)) = Dimensionless

"""
    λ̂(binary)
    lambda_hat(binary)

The second vector of the frame of the binary, `λ̂ = R ŷ R̄ = ℓ̂ × n̂`, as a `QuatVec` of
Quaternionic.  With [`n̂`](@ref) and [`ℓ̂`](@ref), it makes a right-handed triad.
"""
@variable λ̂, lambda_hat = QuatVec(R * 𝐣 * conj(R))
dimension(::typeof(λ̂)) = Dimensionless

"""
    ℓ̂(binary)
    ell_hat(binary)

The third vector of the frame of the binary, `ℓ̂ = R ẑ R̄`, as a `QuatVec` of Quaternionic.
It is normal to the orbital plane, along the orbital angular velocity.
"""
@variable ℓ̂, ell_hat = QuatVec(R * 𝐤 * conj(R))
dimension(::typeof(ℓ̂)) = Dimensionless

"""
    γₚₙ(binary, approximation)
    inverse_separation(binary, approximation)

The PN parameter ``γ_\\mathrm{PN} = G M / (r c^2)``, which papers write as ``γ``.

Its value on a quasicircular orbit comes from a series in `x`, and that formula is not
written yet, so a call raises [`MissingVariable`](@ref PostNewtonian.MissingVariable) unless
the binary stores `γₚₙ` or the approximation replaces it.  It is declared here so that a
reference module can name it.  It stands for a quantity with the power 2 of `1/c` in it, so
inside [`@pn_expansion`](@ref) it is counted as `γₚₙ/c²`, as declared with
[`c⁻¹exponent`](@ref).
"""
@pn_expression γₚₙ, inverse_separation
c⁻¹exponent(::typeof(γₚₙ)) = 2
dimension(::typeof(γₚₙ)) = Dimensionless

"""
    r(binary, approximation)
    separation(binary, approximation)

The separation of the bodies, in the coordinates of the approximation, with ``r = G M /
(γ_\\mathrm{PN} c^2)``.

Its value on a quasicircular orbit comes from the series of [`γₚₙ`](@ref), and that formula
is not written yet, so a call raises [`MissingVariable`](@ref PostNewtonian.MissingVariable)
unless the binary stores `r` or the approximation replaces it.  It is declared here so that
a reference module can name it.  It stands for a quantity with the power −2 of `1/c` in it,
so inside [`@pn_expansion`](@ref) it is counted as `r c²`, as declared with
[`c⁻¹exponent`](@ref).
"""
@pn_expression r, separation
c⁻¹exponent(::typeof(r)) = -2
dimension(::typeof(r)) = 𝐋

"""
    r₀′(binary, approximation)
    r0prime(binary, approximation)

The gauge constant of harmonic coordinates, which appears in the logarithms at 3PN, as in
``\\ln(r / r'_0)``.

It drops out of every observable.  It does not have a formula, so its value is the
replacement that the approximation gives, and the everyday [`PNApproximation`](@ref
PostNewtonian.PNApproximation) gives the total mass [`M`](@ref) by default.
"""
@variable r₀′, r0prime
dimension(::typeof(r₀′)) = 𝐋

"""
    L⃗_N(binary, approximation)
    L_N(binary, approximation)

The Newtonian orbital angular momentum, ``\\vec{L}_N = μ \\vec{x} \\times \\vec{v}``,
written here as `L⃗_N = μ r² Ω ℓ̂`, as a `QuatVec` of Quaternionic.

[Kidder1995](@citet) defines it below Eq. (2.4), and [Racine2008](@citet) uses it in Eq.
(2.10).  The two forms agree where the separation turns about `ℓ̂` at the rate [`Ω`](@ref).
It is computed from [`r`](@ref), so a call raises
[`MissingVariable`](@ref PostNewtonian.MissingVariable) until `r` has a formula, unless the
approximation replaces `r` or `L⃗_N`.

The spins are angular momenta as well, so the total angular momentum is
``\\vec{L} + \\vec{S}``, where ``\\vec{L}`` is the orbital angular momentum whose leading term is
`L⃗_N`; [BoheEtAl2012](@citet) write it as ``\\vec{L} + \\vec{S}/c``, because their spins are
`c` times these.

With `G = c = 1`, its leading value is `μ M / v`, and `v` stands for `v/c`, so inside
[`@pn_expansion`](@ref) it should be counted as `c L⃗_N`, as declared with
[`c⁻¹exponent`](@ref).  A spin doesn't have a power of `v`, so it is counted as `c S⃗`, one
power of `1/c` after `L⃗_N`, as in `@pn_expansion(v * L⃗_N + v * S⃗)`.
"""
@pn_expression L⃗_N, L_N = μ * r^2 * Ω * ℓ̂
c⁻¹exponent(::typeof(L⃗_N)) = -1
# An angular momentum, which is an action per angle, as the spins are.  The formula sets
# 1 rad = 1, since `μ r² Ω` would have the dimension `𝐌 𝐋² 𝐀 / 𝐓`.
dimension(::typeof(L⃗_N)) = 𝐌 * 𝐋^2 / (𝐓 * 𝐀)
