# A binary made from keywords, as in `BBH(; M₁, M₂, χ⃗₁, χ⃗₂, Ω)`.
#
# These are methods of `BBH`, `BHNS`, and `NSNS`, which `bodies.jl` defines.  They choose
# the state type from the names of the keywords: spins given as vectors make a
# `Quasispherical` state, and spins given along `ℓ̂`, or not at all, make a `Quasicircular`
# one.  Exactly one of `v` and `Ω` is given, and every keyword is accepted in either
# spelling.
