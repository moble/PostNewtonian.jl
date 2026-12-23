# The range of frequencies in which a binary is unstable to precession when the spin of the
# heavier body is along `ℓ̂` and the spin of the lighter body is opposite to it.
#
# The range is defined in the module of the paper that gives it, and is given its name in
# the package here.

import PostNewtonian: GerosaEtAl2015b, M₁, M₂, χ₁ˡ, χ₂ˡ, 𝐀, 𝐓

"""
    Ω_ud₊(binary)
    Omega_ud_plus(binary)

The lower bound of the range of frequencies `Ω_ud₊ < Ω < Ω_ud₋` in which a binary whose
spins lie along `ℓ̂` is unstable to precession, if the spin of the heavier body is along
`ℓ̂` and the spin of the lighter body is opposite to it, which is called up–down.

It is the frequency `Ω = π f` at the larger separation of Eq. (2) of
[GerosaEtAl2015b](@citet), where `f` is the frequency of the waves that the paper gives,
evaluated on [`aligned`](@ref)`(binary)`, so that the magnitudes of the spins are those of
their components along `ℓ̂`.  Whether a binary is up–down is a condition on the values of
its spins, which a formula doesn't check, so the frequencies are given for every binary.
[`isupdown`](@ref) checks it, and an evolution of an up–down binary that starts inside the
range logs a warning, as described in the docstring of
[`orbital_evolution`](@ref PostNewtonian.orbital_evolution).

For equal masses both frequencies are zero, so the range is empty, except that `Ω_ud₋` is
not a number if the magnitudes of the spins are also equal.  Without spins both are
infinite, or not a number if the masses are equal.  `Ω_ud₋` is also infinite when the
magnitude of the spin of the heavier body is `q` times that of the lighter, where `q < 1`
is the ratio of the masses.
"""
@variable Ω_ud₊, Omega_ud_plus = GerosaEtAl2015b.Ω_ud₊(aligned(binary))
dimension(::typeof(Ω_ud₊)) = 𝐀 / 𝐓

"""
    Ω_ud₋(binary)
    Omega_ud_minus(binary)

The upper bound of the range of frequencies in which an up–down binary is unstable to
precession, at the smaller separation of Eq. (2) of [GerosaEtAl2015b](@citet), as for
[`Ω_ud₊`](@ref).
"""
@variable Ω_ud₋, Omega_ud_minus = GerosaEtAl2015b.Ω_ud₋(aligned(binary))
dimension(::typeof(Ω_ud₋)) = 𝐀 / 𝐓

"""
    isupdown(binary)

Whether `binary` is up–down: the component along `ℓ̂` of the spin of the heavier body is
positive, and that of the lighter body is negative.

The components along `ℓ̂` are those of [`aligned`](@ref)`(binary)`, on which
[`Ω_ud₊`](@ref) and [`Ω_ud₋`](@ref) are evaluated, and the components across `ℓ̂` are not
looked at.  For equal masses, body 1 is taken as the heavier, but the range of the
instability is then empty.  This is a condition on the values of the spins, so it is a
function of the binary, not a formula.
"""
function isupdown(binary)
    up, down = M₁(binary) ≥ M₂(binary) ? (χ₁ˡ, χ₂ˡ) : (χ₂ˡ, χ₁ˡ)
    return up(binary) > 0 && down(binary) < 0
end
