```@meta
CurrentModule = PostNewtonian
```

# How a binary is evolved

On the page [How a formula is evaluated](@ref), we followed one
formula from the line as it appears in the literature, through the
code that represents it, to the number that is returned.  Here, we
follow one binary through the rest of the package, from the formulas
used to evolve its orbit to the (2,2) mode of the gravitational waves
that it emits.  The parts of the package are introduced in the order
in which the binary reaches them: the state and its binary, the
vocabulary through which its numbers are interpreted, the chosen
approximation, the package's own expressions, a scheme, the evolution,
and the waveform.

The terms of the previous page, such as *quantity*, *formula module*,
*domain*, and *series*, are used here without being introduced again.
Like that page, this one is not needed for using the package.  It is
meant to be read before the source, so that the reader already has a
notion of what each part of the source is for.

The source is arranged in the directories of `src/` that are listed in
the table below, and the directories of each part of the package are
named in its section.  A part may be split between two directories:
the type of an approximation, for example, is in `core/`, and the
approximation constructor used for most purposes is in
`pn_expressions/`.  The main file, `src/PostNewtonian.jl`, includes
the directories in the order of the table, and the code in each
directory uses only the directories above it.  The one exception is
the prelude of a formula module — the imports with which `@formulas`
begins every formula module.  It imports `c` and `G` from
`variables/`, and `swapped` and `aligned` from `binaries/`, but each
only if it already exists when the module is made.  `arithmetic/` and
`formulas/` are described on the previous page, apart from
derivatives, which are described here.

| Directory | Contents |
| :-- | :-- |
| `arithmetic/` | Numbers and series |
| `core/` | The binary, its traits, and the approximation |
| `formulas/` | Quantities, formula modules, and derivatives |
| `variables/` | The vocabulary |
| `binaries/` | The kinds of state, the bodies, and validity |
| `references/` | One reference module for each paper |
| `pn_expressions/` | The package's own expressions |
| `schemes/` | The ways in which a binary changes with time |
| `evolution/` | The solver, and the trajectory that it returns |
| `waveforms/` | The modes of the waves along a trajectory |

## The state and its binary

The binary we follow here consists of two black holes on a
quasicircular orbit, with initial masses 0.6 and 0.4.  Their
dimensionless spins are along the orbital angular velocity, with the
components 0.3 and −0.2.  The standard PN-expansion variable `v` is
0.2, and the phase `Φ` is 0.

```jldoctest binary
julia> using PostNewtonian

julia> binary = BBH(Quasicircular(0.6, 0.4, 0.3, -0.2, 0.2, 0.0));
```

As on the previous page, a [`Binary`](@ref) is composed of a
[`BinaryState`](@ref), a set of numbers that evolve, and
[`BinaryParameters`](@ref), which do not.  In this example the
parameters happen to be empty, but the state is a subtype called
[`Quasicircular`](@ref), which stores six numbers: the masses `M₁` and
`M₂`, the components `χ₁ˡ` and `χ₂ˡ` of the spins along the orbital
angular velocity, the frequency parameter `v`, and the phase `Φ`.
Like every `BinaryState` this object has two identities at the same
time.  First, it is an ordinary [`struct`](@extref Julia
:jl:keyword:`struct`):

```jldoctest binary
julia> fieldnames(typeof(binary.state))
(:M₁, :M₂, :χ₁ˡ, :χ₂ˡ, :v, :Φ)
```

Simultaneously, every `BinaryState` is also a static vector — or more
precisely a [`StaticArrays.FieldVector`](@extref StaticArrays
:jl:type:`StaticArraysCore.FieldVector`):

```jldoctest binary
julia> binary.state
6-element Quasicircular{Float64} with indices SOneTo(6):
  0.6
  0.4
  0.3
 -0.2
  0.2
  0.0
```

This second identity is useful as the standard interface for things
like ODE solvers and optimizers, so that they can operate directly on
`binary.state`.

The call to [`BBH`](@ref) above makes a binary of two black holes with
this state.  Its parameters are [`Bodies`](@ref), and each body is a
[`BlackHole`](@ref), which doesn't have any fields, because the mass
and the spin of a black hole are in the state.  The bodies are read by
the formulas of the parameters by which a body differs from a point
mass, such as the tidal deformability `Λ₁`, which is 0 for a black
hole and is stored in a [`NeutronStar`](@ref
PostNewtonian.NeutronStar).  The package's expressions read those
parameters: the spin–spin terms of the energy need the constant `κ` of
each body, the tidal terms need `Λ`, and some formulas hold only for
black holes, such as the energy that their horizons absorb, which a
domain restricts with [`isbinaryblackhole`](@ref
PostNewtonian.isbinaryblackhole).  The binary of the state alone,
`Binary(state)`, whose parameters are [`NoParameters`](@ref),
therefore can't be evolved, and a formula that reads a body raises
[`MissingVariable`](@ref) for it.

Two traits are declared for each state type: the kind of spins and the
kind of orbit that it can describe.  For `Quasicircular`, they are
[`AlignedSpins`](@ref), declared with [`spin_trait`](@ref), and
[`NoneccentricOrbit`](@ref), declared with [`orbit_trait`](@ref).  The
traits are tested in the domain of a formula module through
predicates, such as these:

```jldoctest binary
julia> using PostNewtonian: isspinaligned, isnoneccentric

julia> isspinaligned(binary), isnoneccentric(binary)
(true, true)
```

The traits are functions of types, so the domain on which a given type
is expected to work is known at compile time.  `Binary` and the traits
are in `src/core/`, and `Quasicircular` and the bodies are in files of
their own in `src/binaries/`.

## The vocabulary

The numbers stored in a binary are read through the quantities of the
vocabulary, the formula module [`PNVariables`](@ref
PostNewtonian.PNVariables) in `src/variables/`.  A field in the state
is read as the quantity of the vocabulary with the same name, and most
of the other quantities of the vocabulary are given by formulas there.
The exceptions are described below.

Each quantity also has a name in ASCII characters, such as
`reduced_mass_ratio` for `ν`.  Both names are public, but neither is
exported, because a user may want the same names for their own
variables.  The package exports only the few names that everyday use
needs, such as `BBH`, `Quasicircular`, and `orbital_evolution`, so
every other name is brought in with `using PostNewtonian: …` where it
is first needed, as several are in this page.  A few names, such as
`v`, `x`, and `c`, are their own ASCII spellings.

```jldoctest binary
julia> using PostNewtonian: M, ν, v, Φ

julia> v(binary), Φ(binary)      # stored in the state
(0.2, 0.0)

julia> M(binary), ν(binary)      # given by formulas of the vocabulary
(1.0, 0.24)
```

Here, `M` and `ν` are not stored in the `Binary`, but can easily be
computed from the stored masses.  This is done with formulas given as
part of their definitions in the vocabulary.

Some quantities of the vocabulary in `PNVariables` are defined, but
don't have formulas.  The gauge constant [`r₀′`](@ref) can't be
computed; it has to be given by the approximation (discussed below).
Others depend on what a state stores.  They include the frame rotor
[`R`](@ref), which turns the axes x̂, ŷ, and ẑ into [`n̂`](@ref),
[`λ̂`](@ref), and [`ℓ̂`](@ref), and the spin vectors [`χ⃗₁`](@ref) and
[`χ⃗₂`](@ref).  Every state has to supply these, whatever its traits,
as listed by [`required_variables`](@ref).  For `Quasicircular`, they
are given formulas in the file of the state, in a formula module of
its own, [`QuasicircularVariables`](@ref
PostNewtonian.QuasicircularVariables), which is instructive and simple
enough that we reproduce it here:

```julia
@formulas module QuasicircularVariables
import PostNewtonian: Quasicircular, R, χ⃗₁, χ⃗₂, Φ, χ₁ˡ, χ₂ˡ, ℓ̂
import Quaternionic: 𝐤

iscompatible(binary, approximation) = true

@variable R(binary::Binary{<:Quasicircular}) = exp(Φ / 2 * 𝐤)
# The orbit of this state does not precess, so `ℓ̂` is ẑ, in the
# number type of the state.
@variable ℓ̂(binary::Binary{<:Quasicircular}) = Base.one(Φ) * 𝐤
@variable χ⃗₁(binary::Binary{<:Quasicircular}) = χ₁ˡ * ℓ̂
@variable χ⃗₂(binary::Binary{<:Quasicircular}) = χ₂ˡ * ℓ̂

end
```

In each of these lines, `@variable` is applied to a quantity that the
module imports from the vocabulary, so rather than defining a new
quantity, it adds a formula to the one that is imported.  The form
`R(binary::Binary{<:Quasicircular})` restricts the formula to a binary
whose state is a `Quasicircular`.  Where a quantity has a formula for
one kind of binary and a general one, the formula for the kind of the
binary is used, by rule 4 in the docstring of [`Quantity`](@ref).
`ℓ̂` is such a quantity.  Its general formula in the vocabulary turns
ẑ by `R`, and the formula here gives ẑ directly, which is exact for
this state and does not evaluate an exponential.

The frame is turned about ẑ by the angle `Φ`, so `ℓ̂` stays along ẑ,
and the spins stay along `ℓ̂`.  Every other quantity follows from
these through the vocabulary.  For example, the total spin `S⃗` is the
sum of `S⃗₁ = G M₁² χ⃗₁ / c` and `S⃗₂ = G M₂² χ⃗₂ / c`, and its
component along `ℓ̂` is `S⃗ ⋅ ℓ̂`.

```jldoctest binary
julia> using PostNewtonian: S⃗, ℓ̂

julia> using LinearAlgebra: ⋅

julia> S⃗(binary) ⋅ ℓ̂(binary) ≈ 0.6^2 * 0.3 + 0.4^2 * (-0.2)
true
```

The tests of the package are *test items*, blocks of tests written
with `@testitem`, which may stand in the source files, where the test
runner finds them.  The test item beside the definition of the state
calls [`check_state`](@ref), which checks, among other things, that
every variable that the traits require can be evaluated on a sample
state.

## The approximation

A binary doesn't record the order at which a series is truncated, or
the conventions by which its numbers are interpreted.  Those are parts
of an [`Approximation`](@ref), as on the previous page, so the same
binary can be evaluated under any number of approximations.  The
constructor for everyday use, [`PNApproximation`](@ref
PNApproximation(::NamedTuple, ::Pair...)), takes the orders and any
replacements.  Each part that is left out takes the package's default:
harmonic coordinates, [`Harmonic`](@ref); spins of conserved norm
under the covariant condition, [`ConservedNormCovariant`](@ref); and
[`KeepIncomplete`](@ref), under which every known term is kept at an
order that is only partly known.

The orders have names, so that some quantities can be truncated at an
order of their own.  [`order`](@ref)`(approximation, q)` is the order
at which the series of the quantity `q` are truncated: the order with
the name that [`order_name`](@ref)`(q)` returns, or else the order
named `default`.  For the members of the family `h`, the modes of the
strain, `order_name` returns `:waveform`, by the declaration
`@order_name h = :waveform`, and for the other quantities on this page
it returns `:default`.  The approximation below truncates the modes at
3PN and the other series at 3.5PN, and it is used again for the
evolution.

```jldoctest binary
julia> using PostNewtonian: ℰ, h, order

julia> split_orders = PNApproximation((default=7//2, waveform=3));

julia> order(split_orders, ℰ), order(split_orders, h[2, 2])
(7//2, 3//1)
```

The conventions are checked in the domains of the reference modules.
The binding energy of [BoheEtAl2012](@citet), for example, holds in
harmonic coordinates and for spins of conserved norm, and the domain
of its module is

```julia
iscompatible(binary, approximation) =
    isnoneccentric(binary) &&
    isharmonic(approximation) &&
    isconservednormcovariant(approximation)
```

An approximation in other coordinates is therefore refused with an
error, in which the formula is named.

```jldoctest binary
julia> using PostNewtonian: ADM

julia> ℰ(binary, PNApproximation(1; coordinates=ADM()))
ERROR: IncompatibleBinary:
A formula was evaluated outside the domain of its formula
module, which is where the function `iscompatible` of that
module is true.
Formula: `PostNewtonian.BoheEtAl2012.E`
Domain: `PostNewtonian.BoheEtAl2012.iscompatible`
Binary: `BBH{Quasicircular{Float64}}`
[...]
```

The type `PNApproximation` and the predicates of the conventions, such
as [`isharmonic`](@ref), are in `src/core/Approximation.jl`.  The
constructor for everyday use is in `src/pn_expressions/choices.jl`,
beside the package's default values for the symbols that papers leave
open, because a default may be a quantity of a paper, such as a
coefficient that a later paper computed for a constant that an earlier
one left open.

## The PN expressions

The expressions for the post-Newtonian quantities used in the
evolution and waveforms come from papers.  Each paper is transcribed
in a reference module, in a file of its own in `src/references/`.  The
files are included in order of publication, so that a reference module
may import from an earlier one.  The docstring of
[`PNExpressions`](@ref PostNewtonian.PNExpressions) lists the
reference modules that each of the package's expressions uses.

A scheme or a waveform is written in terms of the package's own
expressions, and not of any paper's.  The package's expressions are in
the formula module [`PNExpressions`](@ref
PostNewtonian.PNExpressions), in `src/pn_expressions/`, and each is
made of the papers' expressions, named with their modules in front.
Four of them are needed to evolve the binary and compute its modes.
Without their ASCII names, their definitions are these.

```julia
@pn_expression ℰ = @pn_expansion(
    Blanchet2013.E +
        terms(BoheEtAl2012.E, (3 / 2, 5 / 2, 7 / 2)) +
        BoheEtAl2015.Eₛₛ(aligned(binary)) +
        terms(Marsat2014.E(aligned(binary)), 7 / 2, 7 / 2) +
        terms(BiniDamour2013b.E_B, 4, 6) +
        terms(VinesEtAl2011.E₁₂, 5, 6)
)
@pn_expression ℰ′ = Derivative(ℰ, v)
@pn_expression ℱ = @pn_expansion(
    Blanchet2024.ℱ +
    MarsatEtAl2013.ℱₛ +
    BoheEtAl2015.ℱₛₛ(aligned(binary)) +
    terms(Marsat2014.ℱ(aligned(binary)), 7 / 2, 7 / 2) +
    terms(Fujita2012.Ė, 5, 6) - terms(VinesEtAl2011.Ė₁₂, 5, 6)
)
@pn_expression h[ℓ, m] =
    -2M * ν * x * √(16π / 5) *
    if m == 0
        @pn_expansion(-Favata2008.Ĥ[ℓ, 0] + BoyleEtAl2014.ĥₛₚᵢₙ[ℓ, 0])
    else
        @pn_expansion(
            Blanchet2013.ℋ[ℓ, m] +
                terms(BlanchetEtAl2023c.H[ℓ, m], 4, 4) +
                terms(FayeEtAl2014.H[ℓ, m], 7 / 2, 7 / 2) +
                BoyleEtAl2014.ĥₛₚᵢₙ[ℓ, m]
        )
    end
```

[`ℰ`](@ref) is the binding energy, [`ℱ`](@ref) is the energy flux, and
[`h`](@ref) is the family of the modes of the strain, which are the
subject of the last section.  The strain is the combination `h₊ - i
h×` of the two polarizations of the waves, and each mode is multiplied
by the distance to the source.  Inside `@pn_expansion`, the name of a
paper's expression stands for its series, as described on the previous
page under [A series inside a series](@ref).  The flux is therefore
the series of the terms without spins, from [Blanchet2024](@citet),
the series of the spin–orbit terms, from [MarsatEtAl2013](@citet), and
the series of the other papers, added term by term and truncated once.
`terms(q, a, b)` keeps only the terms of `q` from order `a` through
order `b`, so that each paper supplies the terms that the others
don't, and `aligned(binary)` lets a series that holds only for spins
along `ℓ̂` be evaluated with the components of the spins along `ℓ̂`.
The domain of each paper's module is checked when the paper's
expression is evaluated, so the domain of `PNExpressions` is every
binary.

At the Newtonian order, the expressions reduce to the familiar
formulas.  The energy is negative, because the binary is bound.

```jldoctest binary
julia> using PostNewtonian: ℱ

julia> newtonian = PNApproximation(0);

julia> ℰ(binary, newtonian) ≈ -M(binary) * ν(binary) * v(binary)^2 / 2
true

julia> ℱ(binary, newtonian) ≈ 32/5 * ν(binary)^2 * v(binary)^10
true
```

[`ℰ′`](@ref) is the derivative of `ℰ` with respect to `v`, with the
other numbers that the state stores held fixed.  It is a
[`Derivative`](@ref), which is itself a PN expression, so it has a
value and a series, as `ℰ` has.  Its value is not found by
differentiating the formula of `ℰ` term by term.  Instead, `ℰ` is
evaluated once on a copy of the binary in which `v` is a dual number
of ForwardDiff with a unit derivative, and the derivative is read from
the result.  The series of `ℰ′` is found in the same way, coefficient
by coefficient.  The dual numbers have a tag of the package's own, so
a computation that contains `ℰ′` can itself be differentiated with the
dual numbers of ForwardDiff, which the package's own dual numbers then
wrap.  `Derivative` is defined in `src/formulas/derivatives.jl`, which
is the only place where the package makes dual numbers.

```jldoctest binary
julia> using PostNewtonian: ℰ′

julia> ℰ′
Derivative(ℰ, v)

julia> ℰ′(binary, newtonian) ≈ -M(binary) * ν(binary) * v(binary)
true
```

The order through which an expression is completely known is declared
beside it with methods of [`complete_order`](@ref), for the traits of
the spins and of the orbit.  For a state with `AlignedSpins`, such as
`Quasicircular`, `ℰ` is complete through 3.5PN, `ℱ` through 3PN, and
the (2,2) mode of the strain through 2PN.

```jldoctest binary
julia> using PostNewtonian: complete_order, spin_trait, orbit_trait

julia> traits = (spin_trait(binary), orbit_trait(binary));

julia> complete_order(ℰ, traits...)
7//2

julia> complete_order(ℱ, traits...)
3

julia> complete_order(h[2, 2], traits...)
2
```

For a state with [`GenericSpins`](@ref), whose spins may precess, `ℰ`
and `ℱ` are complete only through 1.5PN, because the terms that are
quadratic in the spins begin at 2PN and are taken from papers for the
aligned components alone.  The (2,2) mode is still complete through
2PN.

With [`NoSpins`](@ref), which isn't declared for any state yet, the
three are complete through 4.5PN, 4.5PN, and 4PN.  The order depends
on the traits of the state, which are types, and not on its numbers,
so that of `ℰ` is 3.5PN even for a `Quasicircular` binary whose spins
are both zero.  The declarations are used only under
[`TruncateIncomplete`](@ref); under the default, every known term is
kept.

## A scheme and its tangent

A [`Scheme`](@ref) is a way of turning the formulas into the rate of
change of a binary.  It stores an approximation, and it is independent
of the ODE solver.  The scheme here is [`TaylorT1`](@ref), in
`src/schemes/TaylorT/`.  Its [`tangent`](@ref) is the rate of change
of each number that the state stores.

The rate of change of the frequency parameter follows from the balance
of energy.  The binding energy decreases at the rate `ℱ` at which the
binary radiates energy and at the rates [`Ṁ₁`](@ref) and
[`Ṁ₂`](@ref) at which the horizons of the two black holes absorb it,
so `dℰ/dt = -(ℱ + Ṁ₁ + Ṁ₂)`.  With the masses and the spins held fixed
in `ℰ`, `dℰ/dt = ℰ′ v̇`, so `v̇ = -(ℱ + Ṁ₁ + Ṁ₂) / ℰ′`.  TaylorT1
belongs to a family of schemes, [`TaylorT`](@ref), which differ only
in where the series of this ratio is truncated.  Their rates are PN
expressions in a formula module of the family, [`TaylorTRates`](@ref
PostNewtonian.TaylorTRates), whose domain is every binary on a
noneccentric orbit.

```julia
@pn_expression v̇ₜ₁ = -(ℱ + Ṁ₁ + Ṁ₂) / ℰ′
@pn_expression v̇ₜ₄ = @pn_expansion(-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′)
@pn_expression v̇ₜ₅ = 1 / @pn_expansion(-ℰ′ / (ℱ + Ṁ₁ + Ṁ₂))
```

In [`v̇ₜ₁`](@ref), the ratio is outside any expansion, so each of the
four quantities is a number, evaluated at its own order, and the ratio
is that of the numbers.  In [`v̇ₜ₄`](@ref), the rate of
[`TaylorT4`](@ref), the ratio is expanded as one series and then
evaluated.  In [`v̇ₜ₅`](@ref), the rate of [`TaylorT5`](@ref), the
reciprocal of the ratio, which is `dt/dv`, is expanded instead.  The
three are equal at the Newtonian order, and otherwise they differ by
terms of higher order than the approximation keeps.

The tangent of the family is written with a general method of
`tangent`, which takes a pair of each quantity that changes and its
rate.  The function [`v̇ₜ`](@ref) gives the rate of `v` for a scheme,
such as `v̇ₜ₁` for a TaylorT1.

```julia
function tangent(binary::Binary{<:Quasicircular}, scheme::TaylorT)
    check_bodies(binary)
    a = approximation(scheme)
    return tangent(
        binary,
        M₁ => Ṁ₁(binary, a),
        M₂ => Ṁ₂(binary, a),
        χ₁ˡ => χ⃗̇ₐ₁(binary, a) ⋅ ℓ̂(binary),
        χ₂ˡ => χ⃗̇ₐ₂(binary, a) ⋅ ℓ̂(binary),
        v => v̇ₜ(scheme)(binary, a),
        Φ => Ω(binary, a),
    )
end
```

The phase advances at the rate `Ω`.  The masses change at the rates at
which the horizons absorb energy, and the spins at the rates
[`χ⃗̇ₐ₁`](@ref) and [`χ⃗̇ₐ₂`](@ref) at which they absorb angular
momentum.  Any other stored number would be constant.  The general
method, in `src/schemes/Scheme.jl`, places each rate in the field of
the state with the name of the quantity, and returns the rates in the
layout of the state, because the solver adds them to a state.  The
scheme therefore refers to quantities, and not to the fields of
`Quasicircular`.

```jldoctest binary
julia> using PostNewtonian: tangent, termination

julia> rates = tangent(binary, TaylorT1(newtonian));

julia> round.(rates; sigdigits=3)
6-element Quasicircular{Float64} with indices SOneTo(6):
  0.0
  0.0
 -8.63e-11
  3.38e-11
  7.86e-7
  0.008

julia> v(rates) ≈ 32/5 * ν(binary) * v(binary)^9 / M(binary)
true
```

The tangent has the type of the state, so the quantity `v`, called on
the tangent, gives the rate of `v`, as it gives `v` on any state.  At
the Newtonian order the rate is `v̇ = (32/5) ν v⁹ / M`, and the phase
advances at `Ω = v³ / M`, which is 0.008 here.  The masses don't
change at that order, because the energy that the horizons absorb is
2.5PN beyond the flux.  The rate at which each horizon absorbs angular
momentum isn't placed relative to another series, so its one known
term is kept at every order, and the spins change.

The rates of absorption are those of [Alvi2001](@citet), and they are
in every tangent of the family.  The package's module for that paper
admits only a binary of two black holes, so one with a neutron star,
such as a [`BHNS`](@ref) or an [`NSNS`](@ref), can't be evolved yet,
under any of the three schemes or at any order.  Its tangent raises an
`ArgumentError` in which the absorption is given as the reason.

### The tangent of a binary whose spins precess

The state [`Quasispherical`](@ref PostNewtonian.Quasispherical) stores
the three components of each spin and the four of a quaternion, which
gives the frame rotor `R`.  `BBH` makes a binary with this state when
it is given the spins as vectors, as in
`BBH(; M₁=0.6, M₂=0.4, χ⃗₁=(0.3, 0, 0.3), χ⃗₂=(0, -0.2, 0.1), v=0.2)`.
The tangent for this state refers to the spin vectors and the rotor,
which the state assembles from the numbers that it stores, and
[`stored_rates`](@ref) turns their rates into those of the stored
numbers.

```julia
function tangent(binary::Binary{<:Quasispherical}, scheme::TaylorT)
    check_bodies(binary)
    a = approximation(scheme)
    a′ = PNExpressions.with_separation(a, r(binary, a))
    Ω⃗ = Ω⃗ₚ(binary, a′) + Ω(binary, a) * ℓ̂(binary)
    return tangent(
        binary,
        M₁ => Ṁ₁(binary, a),
        M₂ => Ṁ₂(binary, a),
        χ⃗₁ => Ω⃗ᵪ₁(binary, a′) × χ⃗₁(binary) + χ⃗̇ₐ₁(binary, a),
        χ⃗₂ => Ω⃗ᵪ₂(binary, a′) × χ⃗₂(binary) + χ⃗̇ₐ₂(binary, a),
        R => Ω⃗ * R(binary) / 2,
        v => v̇ₜ(scheme)(binary, a),
        Φ => Ω(binary, a),
    )
end
```

The masses, `v`, and `Φ` change as they do for spins along `ℓ̂`.  Each
spin also precesses, at the angular velocity [`Ω⃗ᵪ₁`](@ref) or
[`Ω⃗ᵪ₂`](@ref).  The frame turns with the binary, at the angular
velocity `Ω⃗` that is the sum of the precession of `ℓ̂`, which is
[`Ω⃗ₚ`](@ref), and the motion along the orbit, `Ω ℓ̂`.  The rate of a
rotor `R` that turns at `Ω⃗` is `Ω⃗ R / 2`.  That rate doesn't change
the norm of the quaternion, but the steps of the solver change it
slightly, so `R` is always the stored quaternion divided by its norm,
and a drift of the norm doesn't affect any formula.

The three rates of precession are functions of the separation
[`r`](@ref), which is not stored, and is found from `v` by solving an
equation.  To solve it only once, the tangent evaluates the precession
under the approximation `a′`, which is `a` with `r` replaced by its
value for this binary.  If the user's approximation already replaces
`r`, that replacement is used as it is.

### The termination, and the contract of a scheme

[`termination`](@ref)`(binary, tangent, scheme)` returns named
numbers, each of which is positive while the evolution may continue.
For the TaylorT schemes it is defined in
`src/schemes/TaylorT/termination.jl`, and the numbers are the
[`validity`](@ref) of the binary, which the termination of every
scheme includes, and the rate of `v`, which is positive while the
binary inspirals.

```jldoctest binary
julia> keys(termination(binary, rates, TaylorT1(newtonian)))
(:M₁, :M₂, :χ₁deficit, :χ₂deficit, :v̇)
```

`M₁` and `M₂` are the masses, and `χ₁deficit` and `χ₂deficit` are `1 -
|χ⃗₁|²` and `1 - |χ⃗₂|²`, by which the square of the magnitude of each
spin falls short of 1.  These conditions apply to any binary, whatever
the scheme, so `validity` is in `src/binaries/validity.jl`.  `v̇` may
change sign at large `v`.  Under TaylorT1, it does so where the value
of `ℱ + Ṁ₁ + Ṁ₂` or that of `ℰ′` does, and under TaylorT4 and
TaylorT5, where the one series that is truncated does.  An example
under TaylorT1 is given in the next section.  The test item beside the
three schemes calls [`check_scheme`](@ref), which checks on sample
binaries that the approximation, the tangent, and the termination of a
scheme are of the kinds described here.

## The evolution and its trajectory

[`orbital_evolution`](@ref) evolves a binary under a scheme, and
returns a [`Trajectory`](@ref).  The evolution runs forward until `Ω`
reaches `Ωₗ`, the *latest frequency*, which is the frequency at the
end of the trajectory.  Times are in the unit of the masses, with `G =
c = 1`.  The total mass of the example binary is 1, and it changes by
less than a millionth as energy passes through the horizons, so `Ω` is
very nearly `v³`, and the evolution below ends at about `v = 0.4`.
Its scheme is TaylorT1 under `split_orders`, which truncates the
dynamics at 3.5PN and the modes at 3PN.

```jldoctest binary
julia> using PostNewtonian: terminated_by, times, Ω

julia> scheme = TaylorT1(split_orders);

julia> trajectory = orbital_evolution(binary, scheme; Ωₗ=0.4^3);

julia> terminated_by(trajectory)
(forward = :Ωₗ,)

julia> Ω(trajectory[end]) ≈ 0.4^3
true

julia> round(v(trajectory[end]); digits=6)
0.4

julia> round(Φ(trajectory[end]) / 2π; sigdigits=2)
61.0

julia> round(last(times(trajectory)); sigdigits=3)
31600.0
```

[`terminated_by`](@ref) returns the name of the condition that ended
the evolution, as a named tuple with an entry for each direction in
which the binary was evolved.  On the way to `Ωₗ`, the binary
completes about 61 orbits, in a time of about 31,600 M.

If the *earliest frequency* `Ωₑ` is given as well, the same binary is
also evolved backward in time, until its frequency has fallen to `Ωₑ`,
which is then the frequency at the start of the trajectory.  The
binary that was given is at the time 0, and the steps before it have
negative times.

```jldoctest binary
julia> both = orbital_evolution(binary, scheme; Ωₑ=0.19^3, Ωₗ=0.4^3);

julia> terminated_by(both)
(backward = :Ωₑ, forward = :Ωₗ)

julia> first(times(both)) < 0 < last(times(both))
true

julia> both(0.0) == binary
true
```

`orbital_evolution` first checks its inputs, once: the binary is
valid, its `v` is positive, its tangent is finite, the other
conditions of the scheme's `termination` are positive, `Ωₗ` is above
the frequency of the binary, and `Ωₑ`, if it is given, is positive and
below it.  It then solves an ODE problem for each direction, with
pieces that are defined in four files of `src/evolution/`.

* In `problem.jl`, the problem [`ODEProblem`](@ref)`(binary, scheme,
  tspan)` is made for the solvers of SciMLBase.  Its initial value is
  the state of the binary.  Its *right-hand side*, the function that
  the solver calls for the rate of change, relabels the solver's
  vector as a state of the initial type, makes the binary with that
  state and the parameters of the initial binary, and returns the
  tangent of the scheme there.  At a state for which a formula isn't
  defined, such as one with a `v` so large that the separation can't
  be found, it returns `NaN`, so that the solver takes a smaller step.
* In `termination.jl`, the callbacks that end an evolution are made.
  One locates the time at which `Ω` reaches `Ωₗ` exactly, or `Ωₑ` in
  an evolution backward.  The other checks after each step that the
  numbers are finite, that the step is longer than the smallest step,
  and that the conditions of the scheme's `termination` are positive.
  The name of the first condition that fails is recorded for
  `terminated_by`, or `:nonfinite` if that condition is `NaN`.  A step
  that is too short, or that has a number that isn't finite, is not
  stored, so the trajectory ends with the step before it.
* In `defaults.jl`, the solver, `Vern9(lazy=false)` of
  OrdinaryDiffEqVerner, is chosen, with the tolerances, the first and
  the smallest steps, and the span of time.  Each of the numbers is
  scaled by the power of the total mass in its unit, and they are
  listed in the docstring of `orbital_evolution`.
* In `Trajectory.jl`, the trajectory is defined, as described in the
  rest of this section.

A keyword of the solver, such as `alg`, `reltol`, `abstol`, or
`callback`, is passed through to it, in both directions, and a
callback that is given acts beside those of the evolution.  The span
of time, `tspan`, is refused, because each direction has its own.
With `saveat`, or with `save_everystep` or `dense` false, the
trajectory does not have the solver's dense output, and it is a set of
steps, as described below.  A vector `saveat` may have times of both
signs, and each direction saves those that it covers.  An evolution
that ends for any reason other than reaching `Ωₗ`, or `Ωₑ`, logs a
warning in which the condition is named, unless `quiet=true` is given.
So does one that starts inside the range of frequencies, from
[`Ω_ud₊`](@ref) to [`Ω_ud₋`](@ref), in which the precession of an
up–down binary is unstable; [`isupdown`](@ref) checks whether a binary
is one.

Without `Ωₗ`, the evolution would continue to the frequency at `v =
1`, which this binary does not reach under 3.5PN.  Near `v = 0.533`,
`ℰ′` passes through zero, so `v̇ₜ₁`, which has it in the denominator,
grows without bound, and the steps of the solver become so small that
the evolution ends by the condition `:dtmin`, with a warning.

A trajectory is a vector of binaries, one for each step that the
solver took, with the time of each step, the scheme, and the
parameters of the binary.  It stores either the solver's own output or
a set of steps, and the type of what it stores is the first parameter
of its type.  The trajectory that an evolution returns stores a
[`Solved`](@ref), which stores the solver's output for each direction,
untouched, and the names of the conditions that ended the evolution.
`ODESolution(trajectory)` returns the output of an evolution forward
alone, and `ODESolution(trajectory, :forward)` and
`ODESolution(trajectory, :backward)` return the two of an evolution in
both directions.  The two outputs aren't merged, but the trajectory is
one vector, in the order of time: the steps backward are read from the
last to the first, and the initial binary, with which both outputs
begin, is included once.

An index gives the [`Binary`](@ref) at a step, made from the state
that is stored there.  A call gives the binary at any time from the
first step through the last, from the solver's *dense output*, which
interpolates between the steps.  At a negative time, that is the dense
output of the evolution backward.

```jldoctest binary
julia> trajectory[1] == binary
true

julia> round(v(trajectory(1000.0)); digits=4)
0.2008
```

A quantity that is called on a trajectory gives its value at each
step, under the approximation of the trajectory's scheme.  To evaluate
it under another approximation, the quantity is broadcast over the
trajectory, as in `ℰ.(trajectory, PNApproximation(2))`.

```jldoctest binary
julia> Ω(trajectory)[end] ≈ 0.4^3
true
```

A selection of steps, such as `trajectory[:]`, or of times, such as
`trajectory(ts)` for a vector `ts` of times, is a trajectory as well,
which stores a set of steps, [`Sampled`](@ref): a vector of times and
a vector of states.  It has the same interface, but it can be
evaluated only at its own times.  An evolution that is given a keyword
such as `saveat` returns a set of steps too, with the name of the
condition that ended it.  [`times`](@ref) and [`states`](@ref) return
the two vectors of either kind of trajectory, and for an evolution
those are the solver's own vectors.

## The co-orbital waveform

In the last part, the modes of the waves are evaluated along a
trajectory, in the *co-orbital frame*, whose axes are `n̂`, `λ̂`, and
`ℓ̂`.  [`coorbital_waveform`](@ref), in `src/waveforms/coorbital.jl`,
evaluates the members `h[ℓ, m]` of the family [`h`](@ref) at each
step, under the approximation of the trajectory, for each `(ℓ, m)`
with `ℓ` from `ℓₘᵢₙ` through `ℓₘₐₓ`, which are 2 and 8 unless they are
given.  It returns them as a [`Waveform`](@ref).

```jldoctest binary
julia> waveform = coorbital_waveform(trajectory; ℓₘₐₓ=2);

julia> size(waveform.modes) == (5, length(trajectory))
true

julia> waveform[2, 2] == h[2, 2](trajectory)
true

julia> round.(abs.(waveform[2, 2][[1, end]]); digits=3)
2-element Vector{Float64}:
 0.058
 0.238
```

The modes are stored in the field `modes` of the waveform, a `Matrix`
with a row for each mode and a column for each step, so the modes of
one time are adjacent in memory.  Here the rows are the five modes
with `ℓ = 2`.  `waveform[ℓ, m]` is one mode at each step, and it is
exactly the member `h[ℓ, m]` evaluated on the trajectory, at 3PN,
which is the order named `waveform` in the approximation of the
trajectory's scheme.  The amplitude of the (2,2) mode grows about as
`v²`, by a factor of about four from the first step to the last.  A
waveform stores its trajectory at its own times, and a quantity that
is called on a waveform gives its value on that trajectory.

The co-orbital frame turns with the binary, so a mode does not have
the phase ``e^{-\mathrm{i} m Φ}`` that it has in an inertial frame.
The strain has the sign of the output of SpEC, the code of the SXS
collaboration, as described in the docstring of `h`.  In the formula
of `h[ℓ, m]`, shown above, the sum of the papers' amplitudes, such as
``\mathcal{H}^{\ell, m}`` of [Blanchet2013](@citet), is multiplied by
a factor, and this is the only place where the package's sign and
normalization of the strain are applied.  The factor is that of
Eq. (327) of Blanchet (2013) without the phase, multiplied by the
distance to the source, with `G = c = 1`.  Its sign is opposite to
that of the paper's factor, because the polarizations are defined in
the paper in a basis turned by 90° from the package's.  At the
Newtonian order, ``\mathcal{H}^{2,2} = 1``.

```jldoctest binary
julia> h[2, 2](binary, newtonian) ≈
           -2M(binary) * ν(binary) * v(binary)^2 * √(16π / 5)
true
```

Because the frame turns with the binary, and the spins are along the
orbital axis, a mode changes only as fast as `v` does, so the few
dozen steps of this evolution are enough to follow each mode through
the 61 orbits.  Other times can be given with the keyword `times`, as
in `coorbital_waveform(trajectory; times=0:100:30_000)`, and the
binary at each of them is then found from the dense output.  In an
inertial frame, the times would have to resolve each orbit.

Each column of the matrix is filled by [`mode_weights!`](@ref), in
`src/waveforms/mode_weights.jl`, which fills a vector with the modes
of one family for one binary.  The modes are in the order of
SphericalFunctions.jl: by `ℓ`, and by `m` from `-ℓ` through `ℓ` for
each `ℓ`.  [`h!`](@ref) is that function for the family `h`.  The type
of each member, such as `h[2, 2]`, has the indices as parameters, so
the loop over the modes is written out when the code is compiled, and
each member's formula is found without dispatch at run time.  A mode
of the spin weight `s` exists only where `ℓ ≥ |s|`, and the
[`spin_weight`](@ref) of `h` is −2, so with an `ℓₘᵢₙ` below 2, the
modes with an `ℓ` below 2 are included as zeros.

## What is not written yet

So far, the package has two state types, either of which can be used
to evolve a binary of two black holes; three schemes; and the modes in
the co-orbital frame.  Most of what is listed below has a place in the
source already, as a file with only a comment in it or as a function
without methods.

* **The evolution of binaries with neutron stars.**  A binary with a
  neutron star can't be evolved yet, because the package has the rates
  of absorption only for a binary of two black holes.  Random binaries
  with neutron stars, `rand(BHNS)` and `rand(NSNS)`, aren't written
  either, because a relation between the constants `κ` and `λ` of a
  neutron star and its tidal deformability `Λ` hasn't been chosen.
* **A default scheme.**  `orbital_evolution` has to be given a scheme,
  because a default hasn't been chosen.
* **The change of the energy with the masses and the spins.**  The
  rate of `v` leaves out the change of `ℰ` as the horizons absorb
  energy and angular momentum.  [`rate`](@ref), the derivative of a
  quantity along a direction in the space of states, such as the
  tangent, would be needed for it and doesn't have methods yet.
* **The inertial frame.**  [`inertial_waveform`](@ref) and
  [`uniform_in_phase`](@ref), which is to choose times that resolve
  each orbit, do not have methods yet.
* **The generated code and the precompilation.**
  `src/evolution/generated.jl` is to contain the code that
  FastDifferentiation generates for a tangent, and
  `src/precompilation.jl` the workload that compiles the usual
  combinations of binary, scheme, and order when the package is
  precompiled.  For now, every tangent is evaluated from the written
  formulas.
* **The layer for GWFrames.**  `src/GWFrames.jl` is to contain the
  functions with which code written against GWFrames, an older Python
  package, can call this one.
