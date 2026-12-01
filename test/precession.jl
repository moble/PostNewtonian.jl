@testitem "Precession conserves J at leading spin-spin order" begin
    # Without radiation reaction, J⃗ = L⃗_N + S⃗₁ + S⃗₂ is conserved at leading spin-spin
    # order (Racine 2008, arXiv:0803.1820, Sec. II).  Here dS⃗ᵢ/dt = Ω⃗ᵪᵢ × S⃗ᵢ, and
    # L⃗_N = (μ M / v) ℓ̂ with dℓ̂/dt = Ω⃗ₚ × ℓ̂.  The terms of dJ⃗/dt that are quadratic in
    # the spins form its even part, (J̇(χ⃗) + J̇(-χ⃗))/2.  At PN order 1/2, the only such
    # terms are the leading spin-spin and quadrupole-monopole terms of Ω⃗ᵪᵢ and the matching
    # term in Ω⃗ₚ.  Their sum must vanish, except along ℓ̂: that component would change
    # |L⃗_N|, which the package determines from v.  The perpendicular part is at most 3e-14
    # of the spin torques, so the test detects a relative error larger than 1e-12 in the
    # term in Ω⃗ₚ.  Without that term, the perpendicular part is between 0.03 and 1 times
    # the spin torques, and with the sign printed in Racine's Eq. (2.10) it is twice as
    # large.
    using Quaternionic: QuatVec, absvec, ⋅, ×
    using Random: Xoshiro
    rng = Xoshiro(2468)

    function J̇(s, sign)
        M₁, M₂ = PostNewtonian.M₁(s), PostNewtonian.M₂(s)
        v, R = PostNewtonian.v(s), PostNewtonian.R(s)
        χ⃗₁, χ⃗₂ = sign * PostNewtonian.χ⃗₁(s), sign * PostNewtonian.χ⃗₂(s)
        s′ = BBH(; M₁, M₂, χ⃗₁, χ⃗₂, R, v, PNOrder=1//2)
        L_N = PostNewtonian.μ(s′) * PostNewtonian.M(s′) / v
        ℓ̂ = PostNewtonian.ℓ̂(s′)
        L̇ = L_N * (PostNewtonian.Ω⃗ₚ(s′) × ℓ̂)
        Ṡ =
            PostNewtonian.Ω⃗ᵪ₁(s′) × PostNewtonian.S⃗₁(s′) +
            PostNewtonian.Ω⃗ᵪ₂(s′) × PostNewtonian.S⃗₂(s′)
        return L̇, Ṡ, ℓ̂
    end

    for _ ∈ 1:100
        s = rand(rng, BBH; v=0.3, PNOrder=1//2)
        L̇₊, Ṡ₊, ℓ̂ = J̇(s, 1)
        L̇₋, Ṡ₋, _ = J̇(s, -1)
        L̇ = (L̇₊ + L̇₋) / 2
        Ṡ = (Ṡ₊ + Ṡ₋) / 2
        J̇⊥ = (L̇ + Ṡ) - ((L̇ + Ṡ) ⋅ ℓ̂) * ℓ̂
        @test absvec(J̇⊥) ≤ 1e-12 * absvec(Ṡ)
    end
end
