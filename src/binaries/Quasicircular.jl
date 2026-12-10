# `Quasicircular`, the state of a binary on a circular orbit whose spins are along `ℓ̂`.
#
# It stores `M₁`, `M₂`, `χ₁ˡ`, `χ₂ˡ`, `v`, and `Φ`.  The file holds the struct, its two
# traits, a formula module, and the test item that calls `check_state`.  The formula module
# has a formula for each variable that the traits require and the state does not store,
# such as the frame rotor and the spin vectors.
