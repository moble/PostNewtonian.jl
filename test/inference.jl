@testitem "PN expressions are inferred" begin
    # On Julia 1.12 and 1.13, a literal power of a `PNTerm`, such as `(v/c)^2`, lost the
    # exponent from its type, so the flux, the energy, the precession rates, and the
    # waveform modes all returned `Any` and allocated, and `TaylorT1!` was about eight
    # times slower than on Julia 1.10.  Nothing tested inference, so this went unnoticed.
    using Quaternionic: QuatVec
    pnsystem = BBH(;
        M₁=0.4, M₂=0.6, χ⃗₁=QuatVec(0.0, 0.5, 0.8), χ⃗₂=QuatVec(0.8, 0.0, 0.5), v=0.2
    )
    @test (@inferred PostNewtonian.𝓕(pnsystem)) isa Float64
    @test (@inferred PostNewtonian.𝓔(pnsystem)) isa Float64
    @test (@inferred PostNewtonian.γₚₙ(pnsystem)) isa Float64
    @test (@inferred PostNewtonian.Ω⃗ₚ(pnsystem)) isa QuatVec{Float64}
end

@testitem "The right-hand side of the evolution does not allocate" begin
    # The generated code of `𝓔′` begins by copying the state into an `SVector`.  After the
    # restructuring of the systems, the length of that `SVector` came from the length of the
    # state, which is known only at run time, so every call to `𝓔′`, and so to `TaylorT1!`,
    # allocated 6448 bytes.  Its length now comes from the type of the system.
    using Quaternionic: QuatVec
    pnsystem = BBH(;
        M₁=0.4, M₂=0.6, χ⃗₁=QuatVec(0.0, 0.5, 0.8), χ⃗₂=QuatVec(0.8, 0.0, 0.5), v=0.2
    )
    # Allocation is measured inside a function, after one call to compile it, so that
    # neither global variables nor compilation are counted.  The type parameters make Julia
    # specialize the function on its arguments; without them, Julia 1.11 boxes the result
    # and reports an allocation that the measured function does not make.
    allocated(f::F, args::Vararg{Any,N}) where {F,N} = (f(args...); @allocated f(args...))

    # Code coverage, which CI measures, instruments every line, and with it the written
    # formulas allocate: on Julia 1.13, `𝓕` allocates 1792 bytes and `TaylorT1!` about 3 kB
    # per call, where neither allocates without it.  So the checks are skipped then.
    coverage = Base.JLOptions().code_coverage != 0
    @test allocated(PostNewtonian.𝓔′, pnsystem) == 0 skip = coverage
    @test allocated(PostNewtonian.γₚₙ′, pnsystem) == 0 skip = coverage
    @test allocated(PostNewtonian.TaylorT1!, similar(pnsystem.state), pnsystem) == 0 skip =
        coverage

    # TaylorT4 and TaylorT5 divide one truncated series by another with
    # `truncated_series_ratio`, whose sums over generators captured a mutable vector and
    # allocated on every call.
    @test allocated(PostNewtonian.TaylorT4!, similar(pnsystem.state), pnsystem) == 0 skip =
        coverage
    @test allocated(PostNewtonian.TaylorT5!, similar(pnsystem.state), pnsystem) == 0 skip =
        coverage
end
