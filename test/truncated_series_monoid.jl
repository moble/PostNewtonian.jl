@testitem "truncated series monoid" begin
    using Symbolics
    using PostNewtonian:
        truncated_series_inverse, truncated_series_product, truncated_series_ratio
    @variables a[1:10] b[1:10] v

    @testset "$N" for N ∈ 0:6
        cₐ = collect(a[1:(N + 1)])
        cᵦ = collect(b[1:(N + 1)])
        A = sum(c * v^(i - 1) for (i, c) ∈ enumerate(cₐ))
        A⁻¹ = sum(c * v^(i - 1) for (i, c) ∈ enumerate(truncated_series_inverse(cₐ)))
        B = sum(c * v^(i - 1) for (i, c) ∈ enumerate(cᵦ))
        function truncate_orders(expr)
            return substitute(expr, Dict(v^n => 0 for n ∈ (N + 1):(2length(a))))
        end

        # Note that we have to engage in some chicanery with a[1] because Symbolics doesn't
        # deal well with fractions, and converts to Float64 too readily.
        full_product = simplify(a[1]^(N + 1) * A * A⁻¹; expand=true)
        truncated_product = simplify(
            truncate_orders(full_product) / a[1]^(N + 1); expand=true
        )
        @test iszero(truncated_product - 1)

        full_product = simplify(A * B; expand=true)
        truncated_product = simplify(truncate_orders(full_product); expand=true)
        full_product = truncated_series_product(cₐ, cᵦ, v)
        @test iszero(simplify(truncated_product - full_product; expand=true))

        @test iszero(simplify(truncated_series_ratio(cᵦ, cᵦ, v) - 1; expand=true))
    end
end

@testitem "truncated_series_ratio(a, b) agrees with long division" begin
    # TaylorT4 and TaylorT5 use the two-argument method for tuples, which evaluates the
    # truncated ratio at expansion value 1.  It is compared here with series long division,
    # which is a different algorithm, in exact rational arithmetic, so that equality must be
    # exact and any error in an index or a limit is detected.  (The method holds the inverse
    # in an `MVector`, which accepts only bits types, so the rationals are
    # `Rational{Int128}` rather than `Rational{BigInt}`; an overflow raises an error rather
    # than giving a wrong answer.)  The numerator may be longer than the divisor, as well as
    # shorter, which exercises the shorter limit of the inner sum in the inverse.
    using Random
    using PostNewtonian: truncated_series_ratio
    rng = Random.Xoshiro(1234)
    randq() = Rational{Int128}(rand(rng, -5:5), rand(rng, 1:4))
    function long_division(a, b)
        N = max(length(a), length(b))
        a′ = [i ≤ length(a) ? a[i] : zero(eltype(a)) for i ∈ 1:N]
        b′ = [i ≤ length(b) ? b[i] : zero(eltype(b)) for i ∈ 1:N]
        c = similar(a′)
        for k ∈ 1:N
            c[k] =
                (a′[k] - sum(b′[j] * c[k - j + 1] for j ∈ 2:k; init=zero(eltype(a)))) /
                b′[1]
        end
        return sum(c)
    end
    for N1 ∈ 1:7, N2 ∈ 1:7
        a = ntuple(_ -> randq(), N1)
        b = (
            Rational{Int128}(rand(rng, 1:5), rand(rng, 1:4)),
            ntuple(_ -> randq(), N2 - 1)...,
        )
        @test truncated_series_ratio(a, b) == long_division(a, b)
    end
end
