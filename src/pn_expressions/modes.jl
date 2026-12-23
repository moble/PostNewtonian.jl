# `h[ℓ, m]`, the modes of the strain in the co-orbital frame.

import PostNewtonian:
    Blanchet2013, BlanchetEtAl2023c, FayeEtAl2014, Favata2008, BoyleEtAl2014
import PostNewtonian: M, ν, x, 𝐋

"""
    h[ℓ, m](binary, approximation)

The mode `(ℓ, m)` of the strain in the co-orbital frame, multiplied by the distance to the
source, with `G = c = 1`, in the unit of the masses.

The strain is `h = h₊ - i h×`, with the sign of the output of SpEC, the code of the SXS
collaboration, whose conventions Scri.jl documents.  The frame turns with the binary, with
its axes along [`n̂`](@ref PostNewtonian.n̂), [`λ̂`](@ref PostNewtonian.λ̂), and [`ℓ̂`](@ref
PostNewtonian.ℓ̂), so a mode does not have the phase ``e^{-\\mathrm{i} m Φ}`` that it has in
an inertial frame.

The modes are assembled from these papers, with the package's sign and normalization:

| Terms | Paper and equation |
|:--- |:--- |
| `m ≠ 0`, without spins | [Blanchet2013](@citet), Eqs. (328)–(330) |
| (2,±2) at 4PN | [BlanchetEtAl2023c](@citet), Eq. (6.17) |
| (3,±3) and (3,±1) at 3.5PN | [FayeEtAl2014](@citet), Eqs. (4.18) |
| `m = 0`, without spins | [Favata2008](@citet), Eqs. (4.3) and (5.8) |
| spins, `ℓ ≤ 4`, through 2PN | [BoyleEtAl2014](@citet), Eqs. (A5) |

For `m ≠ 0` the mode is
```math
h_{\\ell, m} = -2 M ν x \\sqrt{\\frac{16π}{5}} \\, \\mathcal{H}^{\\ell, m} ,
```
where the amplitude ``\\mathcal{H}^{\\ell, m}`` is the sum of the amplitudes of the first
three papers and the spin terms of the last, and the factor is that of Eq. (327) of
Blanchet (2013) times the distance, without the phase.  The sign is opposite to that of the
paper's factor, because the paper measures the polarizations in a basis turned by 90° from
the package's; the same holds for the second and third papers, and Boyle et al. use
Blanchet's sign.  Favata's convention ``α = +1`` gives the package's sign, so the modes of
that paper enter the amplitude with a minus, and its factor ``8 \\sqrt{π/5} \\, η M x``
equals the factor above.

Without spins, every mode is complete through 3PN, the (2,±2) modes through 4PN, and the
(3,±3) and (3,±1) modes through 3.5PN.  With spins, the modes with `m ≠ 0` are complete
through 2PN, and those with `m = 0` only through 0PN, because the order at which the spin
terms of the memory begin is not given in any of the reference modules; that keeps the
Newtonian memory of the (2,0) and (4,0) modes, and the other modes with `m = 0` are then
zero.  In `Float64`, factors of a leading term such as `(ℓ + m)!` exceed the largest float
from `ℓ = 85` on, where the mode raises an `OverflowError`; a `BigFloat` does not have that
limit.

The spin terms of the modes with `ℓ = 2` use the effective spins of
[BuonannoEtAl2012](@citet), which are computed in real numbers before the series is
truncated.  So those five modes raise a `DomainError` for a binary with `κ₁ κ₂ > 1`, such
as one of a black hole, whose `κ` is 1, and a neutron star whose `κ` is greater than 1, at
every order, even without spins.  The other modes are not affected.

The series of each mode is truncated at the `waveform` order of the approximation, or at the
`default` order where it does not specify `waveform`; see [`order_name`](@ref).
"""
@pn_expression h[ℓ, m] =
    -2M *
    ν *
    x *
    √(16π / 5) *
    if m == 0
        @pn_expansion(-Favata2008.Ĥ[ℓ, 0] + BoyleEtAl2014.ĥₛₚᵢₙ[ℓ, 0])
    else
        @pn_expansion(
            Blanchet2013.ℋ[ℓ, m] +
                terms(BlanchetEtAl2023c.H[ℓ, m], 4, 4) +
                terms(FayeEtAl2014.H[ℓ, m], 7 / 2, 7 / 2) +
                BoyleEtAl2014.ĥₛₚᵢₙ[ℓ, m]
        )
    end
@order_name h = :waveform
dimension(::eltype(h)) = 𝐋
complete_order(::eltype(h), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 3
complete_order(::eltype(h), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 2
complete_order(::typeof(h[2, 2]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 4
complete_order(::typeof(h[2, -2]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 4
complete_order(::typeof(h[3, 3]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 7 / 2
complete_order(::typeof(h[3, 1]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 7 / 2
complete_order(::typeof(h[3, -1]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 7 / 2
complete_order(::typeof(h[3, -3]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 7 / 2
# The modes with `m = 0`.  The order at which the spin terms of the memory begin is not in
# any of the reference modules, so with spins only 0PN is complete.
function complete_order(
    ::eltype(h){ℓ,0}, ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}
) where {ℓ}
    return 3
end
function complete_order(
    ::eltype(h){ℓ,0}, ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}
) where {ℓ}
    return 0
end
