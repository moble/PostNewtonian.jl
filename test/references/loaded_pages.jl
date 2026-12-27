@testitem "Every formula of the loaded reference modules evaluates" setup = [
    VocabularySamples
] begin
    # Four reference modules in `src/references` are loaded so far: those of
    # Bohé et al. (2012), Marsat et al. (2013), Blanchet (2013), and Blanchet (2024).  Every
    # formula of each, and every member of a family through `ℓ = 8`, must evaluate to a
    # finite value of the number type of the binary, on `Quasicircular` binaries of
    # `Float64` and `BigFloat`, under the default conventions, which are inside every
    # domain.  A failure means that a formula does not run as transcribed, or that its value
    # is not of the number type of the binary.  A number that is rounded to `Float64` inside
    # a formula and then promoted back to `BigFloat` would pass, because only the type is
    # checked.  The values are not compared with anything; this is not `check_reference`,
    # which is to be written in stage 5.  Of Bohé et al., `γ`, `ϖ`, and `ϖ⃗` need the
    # separation `r`, which does not have a formula until stage 5, and `Ω⃗₂` needs
    # `swapped`, which does not have a method yet, so each must raise `MissingVariable` or
    # `MethodError` rather than return a value.  The domains of Bohé et al. and
    # Marsat et al. name harmonic coordinates and the spins of conserved norm under the
    # covariant condition, so ADM coordinates or the canonical spins of Newton and Wigner
    # must raise `IncompatibleBinary` there, and must not change anything in the modules
    # of Blanchet, whose domains do not name either convention.
    using PostNewtonian: PostNewtonian, Family, Quantity, MissingVariable
    using PostNewtonian: IncompatibleBinary, numbertype
    using PostNewtonian: BoheEtAl2012, MarsatEtAl2013, Blanchet2013, Blanchet2024
    using PostNewtonian: ADM, CanonicalNewtonWigner

    # The quantities that a module defines, once each, with the members of a family of
    # modes for `2 ≤ ℓ ≤ 8` and those of a family indexed by `ℓ` alone for `2 ≤ ℓ ≤ 9`,
    # because the modes through `ℓ = 8` use `σ[9]`.
    function members(family::Family)
        ndims(family) == 1 && return [family[ℓ] for ℓ ∈ 2:9]
        return [family[ℓ, m] for ℓ ∈ 2:8 for m ∈ (-ℓ):ℓ]
    end
    function formulas(reference)
        found = []
        for name ∈ names(reference; all=true)
            isdefined(reference, name) || continue
            q = getfield(reference, name)
            q isa Quantity && push!(found, q)
            q isa Family && append!(found, members(q))
        end
        return unique(found)
    end

    without_r = (BoheEtAl2012.γ, BoheEtAl2012.ϖ, BoheEtAl2012.ϖ⃗)
    without_swapped = (BoheEtAl2012.Ω⃗₂,)
    references = (BoheEtAl2012, MarsatEtAl2013, Blanchet2013, Blanchet2024)
    harmonic_only = (BoheEtAl2012, MarsatEtAl2013)
    @test all(q -> q ∈ formulas(BoheEtAl2012), (without_r..., without_swapped...))

    pn = PNApproximation()
    adm = PNApproximation(; coordinates=ADM())
    canonical = PNApproximation(; spin_variables=CanonicalNewtonWigner())
    for T ∈ (Float64, BigFloat), binary ∈ (sample(T), sample(T; M₁=1, M₂=1, χ₁ˡ=0, χ₂ˡ=0))
        for reference ∈ references, q ∈ formulas(reference)
            if q ∈ without_r
                @test_throws MissingVariable q(binary, pn)
            elseif q ∈ without_swapped
                @test_throws MethodError q(binary, pn)
            else
                value = q(binary, pn)
                @test all(isfinite, value)
                @test numbertype(value) === T
            end
            for other ∈ (adm, canonical)
                if reference ∈ harmonic_only
                    @test_throws IncompatibleBinary q(binary, other)
                else
                    @test q(binary, other) == q(binary, pn)
                end
            end
        end
    end
end
