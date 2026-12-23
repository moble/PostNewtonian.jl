@testitem "The series of the reference modules and the package's expressions are homogeneous" setup = [
    ReferenceSamples, Homogeneity
] begin
    # This item applies the test of homogeneity, from the module `Homogeneity`, to the
    # series of the reference modules in `src/references` and of the package's expressions
    # in `src/pn_expressions`: to each PN expression whose expansion has at least two terms
    # that don't vanish, on each of the samples `aligned_spins`, `precessing`, `with_star`,
    # and `two_stars` that is inside the domain of its module, in harmonic coordinates, with
    # the members of a family for `2 ≤ ℓ ≤ 8`.  A power of `1/c` counted twice, not counted,
    # or placed wrongly changes the exponent of a coefficient by at least 1/2, and the test
    # detects a change of 1e-9.  The test applies only to a series typed in `v` or `x`, so
    # the separation `r`, which is itself a series in `v`, is replaced by the Newtonian
    # `M / v^2`, which scales as `r` does, and Kidder's `ṙ`, a series in `m/r` whose `r` is
    # Kidder's own series, is left out.  The constant `r₀′` and the open functions of Bini
    # and Damour (2013b) don't depend on the speed, so the approximation supplies them as
    # numbers.  Buonanno et al.'s `S⃗₀⁺` raises a `DomainError` for these neutron stars, an
    # open question, so Boyle et al.'s modes are left out for stars, and so are the
    # package's modes with `ℓ = 2`, which hold Boyle et al.'s terms in `S⃗₀⁺`, and its
    # expressions whose reference modules refuse a neutron star, such as the precession of
    # the spins.  The package's expressions place the series of the reference modules by
    # hand, so this test catches a term placed half an order off from the other terms of its
    # series, as those of Kidder, Racine, and `ϖ⃗ₛₛ` could be.  A placing that shifts a whole
    # series, such as the `/ c^5` of Alvi's rates, isn't tested here, because the series
    # then stays homogeneous; that placing is checked against the values of the old package.
    # The estimate `τ` of the time to merger, a ratio of two series, doesn't have a series,
    # and is left out, and the package's modes `Ψ_M` of the supermomentum name the series of
    # the module of Mitman et al. (2022), which is scaled there.  The number of series
    # tested is required exactly, so a series that stops being tested is found.
    using PostNewtonian: PostNewtonian, @formulas, PNApproximation, PNExpression, NoTerm
    using PostNewtonian: expansion, defined_quantities, modulename, with, r, r₀′
    using PostNewtonian: BoyleEtAl2014
    using .ReferenceSamples: aligned_spins, precessing, with_star, two_stars, undetermined
    using .Homogeneity: scaling

    @formulas module Newtonian
    import PostNewtonian: M, v
    iscompatible(binary, approximation) = true
    @variable separation = M / v^2
    end

    files = readdir(joinpath(pkgdir(PostNewtonian), "src", "references"))
    pages = [getglobal(PostNewtonian, Symbol(first(splitext(file)))) for file ∈ files]
    inside(M) = [getglobal(M, n) for n ∈ names(M; all=true) if isdefined(M, n)]
    submodules(M) = [S for S ∈ inside(M) if S isa Module && parentmodule(S) === M]
    modules = [pages; mapreduce(submodules, vcat, pages); PostNewtonian.PNExpressions]
    approximation = PNApproximation(r => Newtonian.separation, r₀′ => 3//2, undetermined...)
    other_variables = ("Kidder1995.CircularOrbits.ṙ", "PNExpressions.τ")
    stars = (with_star, two_stars)
    refused(M::Module, binary) = M === BoyleEtAl2014 && binary ∈ stars
    # The package's modes that hold Boyle et al.'s terms in `S⃗₀⁺`, and its expressions
    # whose reference modules refuse a neutron star: the precession and the absorption.
    starless = ["h[2, $m]" for m ∈ -2:2]
    append!(starless, ["Ω⃗ᵪ₁", "Ω⃗ᵪ₂", "Ω⃗ₚ", "ϖ⃗ₛₛ"])
    append!(starless, ["Ṁ₁", "Ṁ₂", "Ṡ₁", "Ṡ₂", "χ⃗̇ₐ₁", "χ⃗̇ₐ₂"])
    refused(name::String, binary) = binary ∈ stars && name ∈ "PNExpressions." .* starless

    # Whether `q` has a series of two terms or more on `binary` that the test applies to.
    function testable(q, binary)
        q isa PNExpression || return false
        coefficients = expansion(q, binary, approximation).coefficients
        return count(c -> !(c isa NoTerm) && !iszero(c), coefficients) ≥ 2
    end

    checked = String[]
    inhomogeneous = String[]
    for M ∈ modules, binary ∈ (aligned_spins, precessing, with_star, two_stars)
        (M.iscompatible(binary, approximation) && !refused(M, binary)) || continue
        for q ∈ defined_quantities(M, typeof(binary))
            name = "$(modulename(M)).$q"
            refused(name, binary) && continue
            (name ∉ other_variables && testable(q, binary)) || continue
            push!(checked, name)
            p = scaling(v -> expansion(q, with(binary; v), approximation), 0.25)
            p === nothing && push!(inhomogeneous, name)
        end
    end
    @test length(unique(checked)) == 165
    package = (
        "ℰ", "ℱ", "Γ", "Ω⃗ᵪ₁", "Ω⃗ᵪ₂", "Ω⃗ₚ", "Ṁ₁", "Ṁ₂", "Ṡ₁", "Ṡ₂", "h[2, 2]", "h[3, 0]"
    )
    @test [name for name ∈ package if "PNExpressions.$name" ∉ checked] == []
    @test unique(inhomogeneous) == String[]
end
