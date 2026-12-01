# `Quasispherical`, the state of a binary on a noneccentric orbit whose spins may precess.
#
# It stores `M₁`, `M₂`, `v`, `Φ`, and the components of `χ⃗₁`, `χ⃗₂`, and the frame rotor `R`,
# fourteen numbers in all.  The file holds the same things as `Quasicircular.jl`: the
# struct, its traits, the variables that it supplies without storing them, and the test item
# that calls `check_state`.
