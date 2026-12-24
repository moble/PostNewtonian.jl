@testitem "Papers that print the same energy or flux agree term by term" setup = [
    ReferenceSamples
] begin
    # `check_reference` doesn't detect a wrong coefficient in a reference module, but some
    # series are printed by more than one paper, so their modules check each other.  Bohé et
    # al. (2012), Blanchet (2013), and Jaranowski and Schäfer (2013) print the binding
    # energy of a binary without spins through 3PN, and Blanchet et al. (2023c) and Blanchet
    # (2024) print its flux through 4.5PN.  This item compares, in `BigFloat`, the term of
    # each order in one paper's series with that of the first of those papers, to within
    # `ϵ = 8eps(BigFloat)`, about 1e-76 of the term, on binaries of five mass ratios.  Each
    # coefficient is a polynomial in `ν` of degree 4 or less, which five values determine,
    # so a wrong digit, sign, or power of `ν` in either module fails.  An error that the
    # papers share, or that was made alike in both modules, is not detected.  The number of
    # terms is required exactly.  The energies are not compared at 4PN, where Jaranowski and
    # Schäfer print a coefficient as a decimal, and the binaries don't have spins, whose
    # terms only Bohé et al. print.
    using PostNewtonian: expansion, NoTerm
    using PostNewtonian: BoheEtAl2012, Blanchet2013, JaranowskiSchafer2013
    using PostNewtonian: BlanchetEtAl2023c, Blanchet2024
    using .ReferenceSamples: harmonic

    # The terms of the series of `q` through the power `n` of `1/c`, where a power that the
    # series doesn't contain is zero.
    function terms(q, binary, n)
        coefficients = expansion(q, binary, harmonic).coefficients
        return map(c -> c isa NoTerm ? big(0.0) : c, coefficients[1:(n + 1)])
    end

    ϵ = 8eps(BigFloat)
    energies = (BoheEtAl2012.E, Blanchet2013.E, JaranowskiSchafer2013.E)
    fluxes = (BlanchetEtAl2023c.ℱ, Blanchet2024.ℱ)
    for M₂ ∈ (1//10, 1//5, 3//10, 2//5, 1//2)
        binary = BBH(; M₁=1 - M₂, M₂, v=big(1) / 4)
        for (series, n, count_of_terms) ∈ ((energies, 6, 4), (fluxes, 9, 9))
            first_paper = terms(first(series), binary, n)
            @test count(!iszero, first_paper) == count_of_terms
            for q ∈ Base.tail(series), (a, b) ∈ zip(terms(q, binary, n), first_paper)
                @test a ≈ b rtol = ϵ
            end
        end
    end
end
