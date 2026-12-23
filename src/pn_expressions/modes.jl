# `h[ℓ, m]`, the modes of the strain in the co-orbital frame.

import PostNewtonian: Blanchet2013, M, ν, x, 𝐋

"""
    h[ℓ, m](binary, approximation)

The mode `(ℓ, m)` of the strain in the co-orbital frame, multiplied by the distance to the
source, with `G = c = 1`, in the unit of the masses.

The strain is `h = h₊ - i h×`, with the sign of the output of SpEC, the code of the SXS
collaboration, whose conventions Scri.jl documents.  The frame turns with the binary, with
its axes along [`n̂`](@ref PostNewtonian.n̂), [`λ̂`](@ref PostNewtonian.λ̂), and [`ℓ̂`](@ref
PostNewtonian.ℓ̂), so a mode does not have the phase ``e^{-\\mathrm{i} m Φ}`` that it has in
an inertial frame.

For now every mode is that of [Blanchet2013](@citet), with the package's sign and
normalization:
```math
h_{\\ell, m} = -2 M ν x \\sqrt{\\frac{16π}{5}} \\, \\mathcal{H}^{\\ell, m} .
```
The amplitude ``\\mathcal{H}^{\\ell, m}`` is that of Eqs. (328)–(330) of the paper, and the
factor is that of its Eq. (327) times the distance, without the phase.  The sign is opposite
to that of the paper's factor, because the paper measures the polarizations in a basis
turned by 90° from the package's.  The (2,2) mode is given through 3.5PN, the other modes
with `ℓ ≤ 6` through 3PN, and the rest at their leading order, for every `ℓ`.  In `Float64`,
factors of a leading term such as `(ℓ + m)!` exceed the largest float from `ℓ = 85` on,
where the mode raises an `OverflowError`; a `BigFloat` does not have that limit.  The modes
with `m = 0` are also those of the paper: the Newtonian memory in the (2,0) and (4,0) modes,
a term at 2.5PN in the (3,0) mode, and zero in the others.  The terms of the memory at
higher orders are not included yet, and neither are the terms of the spins.

The series of each mode is truncated at the `waveform` order of the approximation, or at the
`default` order where it does not specify `waveform`; see [`order_name`](@ref).
"""
@pn_expression h[ℓ, m] = -2M * ν * x * √(16π / 5) * @pn_expansion(Blanchet2013.ℋ[ℓ, m])
@order_name h = :waveform
dimension(::eltype(h)) = 𝐋
