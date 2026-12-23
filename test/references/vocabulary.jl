@testitem "The vocabulary upholds the contract of a reference module" setup = [
    ReferenceSamples
] begin
    # `check_reference` evaluates every formula of a module on binaries inside its domain,
    # in `Float64`, in `BigFloat`, and in a number type that refuses floating-point
    # numbers, so a number rounded anywhere in the code evaluated on these samples is
    # detected, though a wrong exact coefficient or sign is not.  The vocabulary is made of
    # four formula modules, which admit every binary, so each is called with samples of
    # black holes and neutron stars, with aligned and precessing spins, and in each
    # convention, and without samples outside.
    using PostNewtonian: check_reference
    using PostNewtonian:
        PNVariables, QuasicircularVariables, QuasisphericalVariables, BodyVariables
    using .ReferenceSamples: aligned_spins, equal_masses, precessing, with_star, two_stars
    using .ReferenceSamples: harmonic, adm, canonical

    samples = (
        aligned_spins => harmonic,
        equal_masses => harmonic,
        precessing => harmonic,
        with_star => harmonic,
        two_stars => harmonic,
        aligned_spins => adm,
        aligned_spins => canonical,
    )
    for vocabulary ∈
        (PNVariables, QuasicircularVariables, QuasisphericalVariables, BodyVariables)
        @test isempty(check_reference(vocabulary, samples...))
    end
end
