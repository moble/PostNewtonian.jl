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

@testitem "Every quantity of the vocabulary is public in both of its spellings" begin
    # The vocabulary is what a user and the page of a paper import, so every quantity that
    # the module `PNVariables` defines is brought into `PostNewtonian` and is public there,
    # in its Unicode spelling and in its ASCII one.  None is exported, because a user may
    # want the same names for their own variables.  This item finds the quantities in the
    # module itself, so one that is added there and isn't made public is found.
    using PostNewtonian: PostNewtonian, PNVariables, Quantity, ascii_name, unicode_name

    defined(name) = isdefined(PNVariables, name) ? getglobal(PNVariables, name) : nothing
    quantities = [n for n ∈ names(PNVariables; all=true) if defined(n) isa Quantity]
    @test :χ⃗₁ ∈ quantities && :chi1 ∈ quantities
    for name ∈ quantities
        @test Base.ispublic(PostNewtonian, name)
        @test !Base.isexported(PostNewtonian, name)
        for spelling ∈ (name, ascii_name(name), unicode_name(name))
            @test getglobal(PostNewtonian, spelling) === defined(name)
        end
    end
end
