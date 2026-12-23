@testitem "The reference modules read only conventions that their domains require" setup = [
    ReferenceSamples
] begin
    # A domain that admits both harmonic and ADM coordinates, or both the covariant spins
    # of conserved norm and the canonical spins, doesn't require either one, so every
    # formula of the module must have the same value, exactly, under each.  This item
    # compares every formula of each reference module in `src/references`, with the members
    # of a family for `2 ≤ ℓ ≤ 8`, on each of the samples `aligned_spins` and `precessing`
    # that the domain admits in both conventions.  The comparison is exact, so a formula
    # that reads the coordinates or the spin variables of the approximation, or takes a
    # quantity from a module whose domain restricts them, is found however small the
    # difference.  The number of modules compared is required exactly, so a module that
    # stops being compared is found.
    using PostNewtonian: PostNewtonian, PNApproximation, ADM, CanonicalNewtonWigner
    using PostNewtonian: defined_quantities, modulename, r, r₀′
    using .ReferenceSamples: aligned_spins, precessing, undetermined

    files = readdir(joinpath(pkgdir(PostNewtonian), "src", "references"))
    pages = [getglobal(PostNewtonian, Symbol(first(splitext(file)))) for file ∈ files]
    inside(M) = [getglobal(M, n) for n ∈ names(M; all=true) if isdefined(M, n)]
    submodules(M) = [S for S ∈ inside(M) if S isa Module && parentmodule(S) === M]
    modules = [pages; mapreduce(submodules, vcat, pages)]

    supplied = (r => 16, r₀′ => 3//2, undetermined...)
    harmonic = PNApproximation(supplied...)
    others = (
        PNApproximation(supplied...; coordinates=ADM()),
        PNApproximation(supplied...; spin_variables=CanonicalNewtonWigner()),
    )

    compared = String[]
    for M ∈ modules, binary ∈ (aligned_spins, precessing), other ∈ others
        (M.iscompatible(binary, harmonic) && M.iscompatible(binary, other)) || continue
        push!(compared, modulename(M))
        for q ∈ defined_quantities(M, typeof(binary))
            @test q(binary, other) == q(binary, harmonic)
        end
    end
    @test length(unique(compared)) == 19
end
