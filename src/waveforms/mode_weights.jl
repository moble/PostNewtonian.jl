# Fill an array with radiated mode weights of one family at one instant, in the co-orbital
# frame.
#
# Includes `mode_weights!`, and `h!` and `Ψ_M!`, which are that function for the two
# families of the package.
#
# The mode weights are the coefficients of the modes, such as the values of `h[ℓ, m]` for
# every `(ℓ, m)`.  The loop over a family is unrolled when the code is compiled.  No formula
# appears here.
