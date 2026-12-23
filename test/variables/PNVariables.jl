@testsnippet VocabularySamples begin
    # Binaries for the tests of the vocabulary in `src/variables`, each with a state of a
    # quasicircular orbit with aligned spins, `Quasicircular`, made from exact numbers in
    # the number type `T`.  The defaults describe one binary late in its inspiral, with
    # unequal masses, spins of opposite signs along the orbital angular velocity, and
    # `v = 1/4`.
    using DoubleFloats: Double64

    number_types = (Float32, Float64, Double64, BigFloat)

    function sample(T=Float64; M₁=6//10, M₂=4//10, χ₁ˡ=3//10, χ₂ˡ=-1//5, v=1//4, Φ=1)
        return Binary(Quasicircular(T(M₁), T(M₂), T(χ₁ˡ), T(χ₂ˡ), T(v), T(Φ)))
    end

    # The same binary as one of two black holes, whose bodies give values to the constants
    # `Λ`, `κ`, and `λ` that the package's expressions need.
    black_holes(T=Float64; values...) = BBH(sample(T; values...).state)
end
