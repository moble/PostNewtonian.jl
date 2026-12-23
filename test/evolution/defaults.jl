@testitem "Doubling the masses scales an evolution exactly" setup = [ShortEvolutions] begin
    # The defaults of an evolution are in proportion to the power of the total mass `M`
    # that their units need: the absolute tolerance of each stored number, the first step,
    # the smallest step, the span of time, and the latest frequency `Ωₗ`.  With `G = c = 1`,
    # a binary with twice the masses and the same `v`, `Φ`, and spins evolves in the same
    # way over twice the time, because every rate of change is halved and every step
    # doubled.  Doubling is exact in floating point, so the two evolutions must take the
    # same steps exactly, with the times and the masses doubled and every `v` and `Φ` equal.
    # This item checks that for an evolution that reaches `Ωₗ` at 0PN and for one that ends
    # by the smallest step at 3.5PN.  A failure means that a default does not scale with the
    # total mass, so that the accuracy of an evolution would depend on the unit of mass.
    using PostNewtonian: terminated_by, times, M, v, Φ

    for (order, u) ∈ ((0, 1//5), (7//2, 9//20))
        scheme = TaylorT1(PNApproximation(order))
        light = at(u)
        heavy = BBH(Quasicircular(2 * 0.6, 2 * 0.4, 0.3, -0.2, float(u), 0.0))
        one = orbital_evolution(light, scheme; quiet=true)
        two = orbital_evolution(heavy, scheme; quiet=true)
        @test terminated_by(one) == terminated_by(two)
        @test times(two) == 2times(one)
        @test M.(two) == 2M.(one)
        @test v.(two) == v.(one)
        @test Φ.(two) == Φ.(one)
    end
end

@testitem "Each stored quantity declares its mass dimension" setup = [ToyFormulas] begin
    # The absolute tolerance of each number that a state stores is `ϵ` times the power of
    # the total mass in its unit, which `mass_dimension` declares beside the definition of
    # each quantity that a state stores.  This item checks the six quantities that
    # `Quasicircular` stores, exactly: 1 for the masses, and 0 for the spins, `v`, and `Φ`.
    # The toy state `Orbit` stores quantities of a toy vocabulary that do not declare one,
    # and the method that reads the power for a field of a state must name the field in an
    # error.  A failure means that an evolution would not scale with the total mass, or
    # that a missing declaration would not be reported where it is needed.
    using PostNewtonian: mass_dimension, M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ
    using .ToyFormulas: Orbit

    @test map(mass_dimension, (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)) === (1, 1, 0, 0, 0, 0)
    @test_throws "stores needs a method of `mass_dimension`" mass_dimension(Orbit, 1)
    @test_throws "Field: `M₁`" mass_dimension(Orbit, 1)
end

@testitem "The span of time ends at four Newtonian times to merger" setup = [
    ShortEvolutions, ToySchemes
] begin
    # The span of time of an evolution runs to four times the Newtonian estimate of the
    # time to merger, `5M/(256 ν v⁸)`, which is the time in which `v` of the Newtonian chirp
    # grows without bound, so that an evolution whose `v̇` falls toward zero without
    # changing sign still ends.  This item evolves a binary under the toy scheme
    # `Crawling`, whose `v` grows a thousand times more slowly than that of TaylorT1, and
    # checks that the evolution ends by `tspan` exactly at the end of that span, which is
    # computed here to within `ϵ = 8eps()`.  A failure means that an evolution that stalls
    # could run for as long as the solver allows, or end too soon.
    using PostNewtonian: terminated_by, times, M, ν, v
    using SciMLBase: ODESolution
    using .ToySchemes: Crawling

    ϵ = 8eps()
    binary = at(1//5)
    trajectory = orbital_evolution(binary, Crawling(PNApproximation(0)); quiet=true)
    @test terminated_by(trajectory) == (forward=:tspan,)
    merger = 5M(binary) / (256ν(binary) * v(binary)^8)
    @test ODESolution(trajectory).prob.tspan[1] == 0
    @test ODESolution(trajectory).prob.tspan[2] ≈ 4merger rtol = ϵ
    @test times(trajectory)[end] == ODESolution(trajectory).prob.tspan[2]
end
