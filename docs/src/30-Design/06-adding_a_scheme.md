```@meta
CurrentModule = PostNewtonian
```

# Adding a scheme

A scheme is a subtype of [`Scheme`](@ref), a way of turning the
formulas into the rate of change of a binary.  This page shows what a
new scheme supplies, using the schemes [`TaylorT1`](@ref),
[`TaylorT4`](@ref), and [`TaylorT5`](@ref) as the example, and how its
contract is checked.  Their files are in `src/schemes/TaylorT/`.  The
place of a scheme in an evolution is described on the page
[How a binary is evolved](@ref).

## The four things a scheme supplies

**A type that stores an approximation, and a method of
`approximation`.**  The approximation is the only thing that the three
schemes store.  The solver and its tolerances are not parts of a
scheme.

```julia
abstract type TaylorT <: Scheme end

struct TaylorT4{A<:Approximation} <: TaylorT
    approximation::A
end

approximation(scheme::TaylorT) = scheme.approximation
```

These schemes have a common abstract type, [`TaylorT`](@ref), because
they differ in one rate alone, so the functions below are written once
for all three.  A scheme without such relatives is a subtype of
`Scheme` itself.

**A method of `tangent` for each kind of state that the scheme can
evolve.**  It gives the rate of each quantity that changes, as a pair
of the quantity and its rate, to the general method of
[`tangent`](@ref), which places the rates in the layout of the state.
Any stored number that isn't named is constant.  For a state whose
spins precess, the pairs are these:

```julia
tangent(
    binary,
    M₁ => Ṁ₁(binary, a),
    M₂ => Ṁ₂(binary, a),
    χ⃗₁ => Ω⃗ᵪ₁(binary, a′) × χ⃗₁(binary) + χ⃗̇ₐ₁(binary, a),
    χ⃗₂ => Ω⃗ᵪ₂(binary, a′) × χ⃗₂(binary) + χ⃗̇ₐ₂(binary, a),
    R => Ω⃗ * R(binary) / 2,
    v => v̇ₜ(scheme)(binary, a),
    Φ => Ω(binary, a),
)
```

The state [`Quasispherical`](@ref PostNewtonian.Quasispherical) stores
`M₁`, `M₂`, `v`, and `Φ`, but it assembles the vectors `χ⃗₁` and `χ⃗₂`
and the rotor `R` from the components that it stores.  A pair may name
a quantity of either sort.  The rate of a vector is a vector, that of
the rotor is a quaternion, and [`stored_rates`](@ref), which has a
method for each quantity that a state assembles, turns them into the
rates of the components.  The scheme therefore doesn't refer to the
fields of the state.  A pair that names any other quantity raises an
`ArgumentError`.

If the scheme needs a rate that the package doesn't have, the rate is
a PN expression in a formula module beside the scheme, as `v̇ₜ₄` is in
[`TaylorTRates`](@ref PostNewtonian.TaylorTRates), with its dimension
and the order through which it is completely known.  A tangent should
raise an error for a binary that it doesn't describe, and give the
reason, as these do for a binary with a neutron star.

**A method of `termination`.**  It returns named numbers, each of
which is positive while the evolution may continue.  They have to
include those of [`validity`](@ref), which any binary must satisfy,
and the scheme adds its own:

```julia
function termination(binary, tangent, scheme::TaylorT)
    return (; validity(binary)..., v̇=v(tangent))
end
```

The tangent has the layout of the state, so `v(tangent)` is the rate
of `v`.  The name of the number that stopped being positive is what
[`terminated_by`](@ref) returns.

**A test item beside the definition that calls `check_scheme`.**  It
is described in the next section.

## The contract

[`check_scheme`](@ref) checks that a scheme upholds the contract of a
`Scheme` on sample binaries.  On each sample, the tangent must have
the type of the state, its numbers must be finite, and the compiler
must be able to infer its type.  The termination must give named
numbers that include those of `validity`.  Each problem is a sentence
of the list that `check_scheme` returns, so the list is empty for a
scheme that upholds the contract.

```jldoctest scheme
julia> using PostNewtonian

julia> using PostNewtonian: check_scheme, TaylorT4

julia> aligned = BBH(Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0));

julia> nonspinning = BBH(Quasicircular(0.5, 0.5, 0.0, 0.0, 0.2, 0.0));

julia> χ⃗₁, χ⃗₂ = (0.1, 0.2, 0.3), (-0.2, 0.1, 0.4);

julia> precessing = BBH(; M₁=0.6, M₂=0.4, χ⃗₁, χ⃗₂, v=0.25);

julia> scheme = TaylorT4(PNApproximation(7//2));

julia> isempty(check_scheme(scheme, aligned, nonspinning, precessing))
true
```

The samples are given by the caller, because a scheme may be written
only for some kinds of state.  There should be at least one of each
kind of state that it can evolve, and one for each case in which a
formula could fail.  For the TaylorT schemes, those are a binary
whose spins are zero, and so don't have a direction; one with equal
masses, for which a term with the difference of the masses is zero;
and one with spins along `ℓ̂` in the state that allows precession.  The
test item gives each of them in `Float32`, `Float64`, `Double64`, and
`BigFloat`, at the Newtonian order, at 3.5PN, and with every known
term.

`check_scheme` doesn't check the values of the rates.  Those are
tested in `test/schemes/`, against rates that are computed there in
another way and against those of the earlier version of the package.
