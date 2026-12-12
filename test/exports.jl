@testitem "The package exports only the names of the everyday path" begin
    # `using PostNewtonian` brings in only the names that everyday use needs: the types that
    # make a binary and an approximation, the scheme, and the functions that evolve a binary
    # and make its waveform.  Every other name is public, so that it can be imported by
    # name, but isn't exported, because a user may want the same names for their own
    # variables.  This item compares the exported names exactly with that list and the name
    # of the module itself, which every module exports, so it fails when a name is exported
    # by mistake or when an everyday name is left out.
    using PostNewtonian: PostNewtonian

    everyday = [
        :Binary,
        :BBH,
        :Quasicircular,
        :PNApproximation,
        :TaylorT1,
        :orbital_evolution,
        :coorbital_waveform,
        :inertial_waveform,
    ]
    exported = filter(name -> Base.isexported(PostNewtonian, name), names(PostNewtonian))
    @test sort(exported) == sort([:PostNewtonian; everyday])
end
