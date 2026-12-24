```@meta
CurrentModule = PostNewtonian
```

# Building a binary

A binary is constructed from keywords giving its masses, its spins,
and its frequency.  This page shows how the keywords determine the
kind of state that the binary is based on, how binaries with neutron
stars are constructed, how the quantities of a binary are read, and
how one binary is made from another.

## Keywords

[`BBH`](@ref) constructs a binary of two black holes.  The masses are
`M₁` and `M₂`, and the frequency is given either as the PN-expansion
variable `v` or as the orbital frequency `Ω`.  Spins along the orbital
axis are given as their components `χ₁ˡ` and `χ₂ˡ`, which are 0 if
they are left out:

```jldoctest binaries
julia> using PostNewtonian

julia> binary = BBH(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.2);

julia> typeof(binary.state)
Quasicircular{Float64}
```

Spins that point in any direction are given as vectors, `χ⃗₁` and
`χ⃗₂`, and the orientation of the binary as the frame rotor `R`.
Either one makes a [`Quasispherical`](@ref
PostNewtonian.Quasispherical) state, whose spins and orbital plane may
precess:

```jldoctest binaries
julia> precessing = BBH(; M₁=0.6, M₂=0.4, χ⃗₁=(0.1, 0.2, 0.3), v=0.2);

julia> typeof(precessing.state)
PostNewtonian.Quasispherical{Float64}
```

A spin may be a tuple of three numbers, a vector, or a `QuatVec` of
Quaternionic, and the rotor is the identity if it is left out.  Both
forms of spin can't be given at once, and exactly one of `v` and `Ω`
must be given.  The phase `Φ` is 0 if it is left out.  The numbers are
converted to one floating-point type, so a single `BigFloat` among
them gives a binary of `BigFloat`.  The function that chooses the
state is [`BinaryState`](@ref) with keywords, which `BBH` calls.

Every keyword of `BBH` may also be given in its ASCII form, which is
the name of the quantity in ASCII, as in `M1`, `chi1_ell`, or `Omega`:

```jldoctest binaries
julia> BBH(; M1=0.6, M2=0.4, chi1_ell=0.3, chi2_ell=-0.2,
           v=0.2) == binary
true
```

The state types may be called with the same keywords, as in
`Quasicircular(; M₁=0.6, M₂=0.4, v=0.2)`, or with all of their
stored numbers in order, as in
`Quasicircular(0.6, 0.4, 0.3, -0.2, 0.2, 0.0)`.

## Neutron stars

A neutron star is described by three numbers that are stored in its
body, a [`NeutronStar`](@ref PostNewtonian.NeutronStar): the tidal
deformability `Λ`, and the constants `κ` and `λ` of the quadrupole and
of the octupole that the star's spin induces.  [`BHNS`](@ref
PostNewtonian.BHNS) builds a binary of a black hole and a neutron
star, which is body 2, from those numbers as `Λ₂`, `κ₂`, and `λ₂`,
and the keywords of the state.  [`NSNS`](@ref PostNewtonian.NSNS)
builds a binary of two neutron stars in the same way, with `Λ₁`, `κ₁`,
and `λ₁` as well.  The numbers here are only for illustration:

```jldoctest binaries
julia> using PostNewtonian: BHNS, Λ₁, Λ₂, isbinaryblackhole

julia> mixed = BHNS(; M₁=0.6, M₂=0.4, v=0.2, Λ₂=400, κ₂=6, λ₂=12);

julia> Λ₁(mixed), Λ₂(mixed)
(0.0, 400.0)

julia> isbinaryblackhole(mixed), isbinaryblackhole(binary)
(false, true)
```

A black hole has `Λ = 0` and `κ = λ = 1`, so these quantities have
values on every binary of bodies.  Whether both bodies are black holes
is known from the type of the binary, as
[`isbinaryblackhole`](@ref PostNewtonian.isbinaryblackhole), so a
formula that holds only for black holes can be restricted to them.

The tidal deformability `Λ` enters the binding energy `ℰ` and the flux
`ℱ` first at 5PN [VinesEtAl2011](@cite), so at 3.5PN they don't
depend on it.

## Reading quantities

Every quantity of the package is a function of the binary.  The ones
that the state stores are read from it, and the others are computed
by formulas:

```jldoctest binaries
julia> using PostNewtonian: ν, Ω, χ⃗₁, ℓ̂

julia> using LinearAlgebra: ⋅

julia> ν(binary), Ω(binary)
(0.24, 0.008000000000000002)

julia> χ⃗₁(precessing) ⋅ ℓ̂(precessing)
0.3
```

The names of the quantities are public but not exported, so they are
brought in with `using PostNewtonian: …`.  Each has an ASCII spelling
as well, such as `reduced_mass_ratio` for `ν`.  The formulas of the
PN expressions, such as the binding energy `ℰ`, are also called with
an approximation, as in `ℰ(binary, PNApproximation())`.

## One binary from another

[`with`](@ref) changes some of the values that the state stores, in
either spelling, and keeps the rest:

```jldoctest binaries
julia> using PostNewtonian: with, v

julia> v(with(binary; v=0.25))
0.25
```

[`swapped`](@ref) exchanges the labels of the two bodies, so that
body 1 becomes body 2, and the frame turns by half a turn about the
orbital axis to match.  [`aligned`](@ref) keeps only the components
of the spins along the orbital axis, which makes a `Quasicircular`
binary from a precessing one:

```jldoctest binaries
julia> using PostNewtonian: swapped, aligned, M₁, χ₁ˡ

julia> M₁(swapped(binary)), χ₁ˡ(swapped(binary))
(0.4, -0.2)

julia> typeof(aligned(precessing).state), χ₁ˡ(aligned(precessing))
(Quasicircular{Float64}, 0.3)
```

[`solved`](@ref) finds the binary in which a PN expression has a given
value, by varying one stored variable.  Here, the binding energy is
made `-0.006` by changing `v`:

```jldoctest binaries
julia> using PostNewtonian: solved, ℰ

julia> approximation = PNApproximation();

julia> root = solved(binary, ℰ => -0.006, approximation; varying=v);

julia> ℰ(root, approximation) ≈ -0.006
true
```

A state of any type is also made from any binary, by evaluating the
quantity that each of its fields stores, as in
`Quasispherical(binary)`.
