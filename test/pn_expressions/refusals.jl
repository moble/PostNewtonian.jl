@testitem "The expressions refuse binaries outside the domains of their papers" setup = [
    NonspinningStates
] begin
    # The terms of Racine (2008) and the rates of Alvi (2001) hold only for black holes,
    # so the precession of the spins and of the orbit and the absorption at the horizons
    # refuse a binary with a neutron star, and the fit of Hanna et al. (2008) for the ISCO
    # holds only without spins, so `Ω_ISCO` refuses a state that can have spins.  Each
    # refusal is an `IncompatibleBinary` whose message has the package's form: the type
    # on its first line, lines of at most 60 characters apart from those that show a
    # value, the formula that was refused on a line of its own, and the docstring to read
    # at its end.  `Ω_ISCO` must accept a state without spins.  A failure means that an
    # expression would give a binary terms outside the domain of their papers, or that the
    # formula that refused it would be missing from the message.
    using PostNewtonian: Ω⃗ᵪ₁, Ω⃗ₚ, Ṁ₁, Ω_ISCO, IncompatibleBinary, BHNS
    using .NonspinningStates: nonspinning

    with_star = BHNS(;
        M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1, Λ₂=400, κ₂=6.2, λ₂=12.1
    )
    spinning = BBH(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1)
    refusals = (
        (() -> Ω⃗ᵪ₁(with_star, PNApproximation()), "Racine2008.Ω⃗₁"),
        (() -> Ω⃗ₚ(with_star, PNApproximation()), "Racine2008.L̇⃗_Nₛₛ"),
        (() -> Ṁ₁(with_star, PNApproximation()), "Alvi2001.Ṁ₁"),
        (() -> Ω_ISCO(spinning), "HannaEtAl2008.Ω_ISCO"),
    )
    for (evaluate, formula) ∈ refusals
        @test_throws IncompatibleBinary evaluate()
        message = try
            evaluate()
        catch exception
            sprint(showerror, exception)
        end
        lines = split(message, '\n')
        @test first(lines) == "IncompatibleBinary:"
        for line ∈ lines
            occursin(r"^[A-Z][a-z]+: `", line) || @test length(line) ≤ 60
        end
        @test "Formula: `PostNewtonian.$formula`" ∈ lines
        @test occursin("See the docstring of `IncompatibleBinary`", message)
        @test endswith(message, ".")
    end
    @test Ω_ISCO(nonspinning()) > 0
end

@testitem "The modes with ℓ = 2 raise a `DomainError` for κ₁ κ₂ > 1" begin
    # The spin terms of the modes `h[2, m]` use the effective spins of Buonanno et al.
    # (2012), which are computed in real numbers before the series is truncated, so for a
    # binary whose constants `κ₁` and `κ₂` of the quadrupole have `κ₁ κ₂ > 1`, these five
    # modes raise a `DomainError` at every order, even at 0PN and without spins, while the
    # other modes evaluate.  Whether the domain of the module of Buonanno et al. should
    # exclude such binaries, or the module should write the products of the effective spins
    # in a form that stays real, is an open question.  This item states the present behavior
    # exactly, so that it fails when the question is settled.
    using PostNewtonian: h, BHNS

    with_star = BHNS(; M₁=0.6, M₂=0.4, χ₁ˡ=0.0, χ₂ˡ=0.0, v=0.3, Φ=0, Λ₂=400, κ₂=5, λ₂=10)
    for m ∈ -2:2
        @test_throws DomainError h[2, m](with_star, PNApproximation(0))
    end
    for ℓ ∈ 3:4, m ∈ (-ℓ):ℓ
        @test isfinite(h[ℓ, m](with_star, PNApproximation(0)))
    end
end
