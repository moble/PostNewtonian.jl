```@meta
CurrentModule = PostNewtonian
```

# How a formula is evaluated

A formula is typed into this package once, almost as its paper prints
it.  From that one line, the package computes the value of the formula
for any binary, truncated at any post-Newtonian (PN) order, in the
type of number that the binary stores.  It can also return the series
of the formula, term by term.  How it does so is explained here, by
following one formula through, from the line that is typed to the
number that is returned.  Each part of the machinery is introduced
along the way.

This page is not needed for using the package, or for adding a paper
to it.  It is meant to be read before the source in `src/arithmetic/`
and `src/formulas/`, so that the reader already has a notion of what
each function there is for.  Those functions are listed in the [last
section](@ref formula-index).

## Example formula

Equation (483) of [Blanchet2024](@citet) gives the energy flux
``\mathcal{F}`` of the gravitational waves from a binary on a
quasicircular orbit, as a factor times a series.  Its first three
terms are

```math
\mathcal{F} = \frac{32c^5}{5G} ν^2 x^5 \biggl\{ 1
  + \Bigl(-\frac{1247}{336} - \frac{35}{12} ν\Bigr) x
  + 4π x^{3/2} + \cdots \biggr\} .
```

Here ``ν`` is the symmetric mass ratio, and ``x = (G M Ω /
c^3)^{2/3}`` is the usual PN parameter for a binary of total mass
``M`` and orbital frequency ``Ω``.  It is the square of the orbital
speed ``v`` in units of ``c``.  In the package, those three terms are
part of this definition:

```julia
@pn_expression ℱ =
    32c^5 / 5G * ν^2 * x^5 * @pn_expansion(
      1 + (-1247/336 - 35/12 * ν)x + 4π * x^(3/2)
    )
```

The `@pn_expression` macro has been created so that the code looks as
similar as possible to the equation rendered by latex.  For it to
compute anything, though, four things have to happen that are not
immediately apparent in the code.

1. The names `ν` and `x` have to become the numbers of the particular
   binary for which we want to know the value of `ℱ`.
2. The powers of ``1/c`` have to be counted, so that the series can be
   truncated at the desired PN order.  The series is printed in powers
   of ``x``, and the factor of ``1/c^2`` in ``x`` does not appear
   anywhere in the line.
3. This same code has to return a value when a value is requested, and
   a series when a series is requested.
4. The coefficients — like `-1247/336` and `4π`, for example — have
   to stay exact until the type of number is known.  Julia by itself
   would round both to a `Float64` at once — even if we want the
   answer with a different precision.

Each of these four is explained more fully in a section below:

* [Where a value comes from](@ref formula-value),
* [Counting powers of 1/c](@ref formula-counting),
* [A value or a series](@ref formula-reducer), and
* [Exact numbers](@ref formula-exact).

The other sections set up the examples, show the method that the one
line becomes, and list where each piece is in the source.

## What the examples need

The package has the shared definitions that a formula needs, in the
module [`PNVariables`](@ref PostNewtonian.PNVariables), and one kind
of binary, [`Quasicircular`](@ref).  Both are larger than an example
needs, so the examples on this page define small ones, which can be
read whole.  Their names begin with `Simple`, so that they are not
mistaken for the package's own.  The examples are run whenever the
documentation is built, and what they print is checked against what is
shown here.

We begin by defining a simple [`Binary`](@ref) — a set of numbers with
names: a *state*, which evolves, and *parameters*, which do not.  Each
is a struct with a field for each number.  The state below is the
orbital speed `v` and the orbital phase `Φ`.  Those are two numbers of
the type `T`, so `2` and `T` are the parameters of its supertype,
`BinaryState{2,T}`.  The parameters are the two masses, which do not
evolve in this example.  With the line after the two structs, a state
of this type is declared to describe only quasicircular orbits.  (The
second and third lines of the example bring in names that the package
does not export.)

```jldoctest formula
julia> using PostNewtonian

julia> using PostNewtonian: @formulas, NoneccentricOrbit, expansion

julia> using PostNewtonian: BinaryState, BinaryParameters

julia> struct SimpleOrbit{T} <: BinaryState{2,T}
           v::T
           Φ::T
       end

julia> struct SimpleMasses{T} <: BinaryParameters
           M₁::T
           M₂::T
       end

julia> PostNewtonian.orbit_trait(::Type{<:SimpleOrbit}) =
           NoneccentricOrbit;

julia> binary = Binary(SimpleOrbit(0.23, 0.0), SimpleMasses(0.6, 0.4));
```

Formulas are typed in **formula modules**, which the macro
[`@formulas`](@ref) makes.  A quantity can only be defined inside
one, and a definition anywhere else is an error.  The first one here
is the **vocabulary**, the module of the quantities that many papers
share.  Note that this is a simplified version of the vocabulary
already in the package, which has many more quantities and formulas,
but also already has each of these:

```jldoctest formula
julia> @formulas module SimpleVocabulary
       iscompatible(binary, approximation) = true
       @variable M₁
       @variable M₂
       @variable M = M₁ + M₂
       @variable ν = M₁ * M₂ / M^2
       @variable v::PNExpansionVariable{1}
       @variable x::PNExpansionVariable{2} = v^2
       @variable Φ
       @variable c::PNExpansionVariable{-1} = 1
       @variable G = 1
       end;

julia> PostNewtonian.vocabulary(::Type{<:SimpleOrbit}) = SimpleVocabulary;
```

Each line with [`@variable`](@ref) defines one quantity.  `M₁`, `M₂`,
`v`, and `Φ` are defined without a formula, because the binary stores
them, and `M`, `ν`, and `x` each have a formula in terms of the
others.  `c` and `G` are both defined to be 1.  The types on `v`, `x`,
and `c` are about counting powers of ``1/c``, and they are explained
in the section on [counting](@ref formula-counting).

The line with `iscompatible` is the *domain* of the module: the
binaries to which its formulas apply.  Every formula module has one,
and the formulas of this one apply to every binary.  The line after
the module makes it the vocabulary of a `SimpleOrbit`, so that a field
of the state, or of the parameters beside it, is read as the value of
the quantity of the same name in this module.

The second formula module we will write is for a paper.  The formula
module of a paper is called a **reference module**, and in the package
it is named by the paper's BibTeX key, which is `Blanchet2024` for
this one.  This one will be a greatly simplified version of that full
module, which has many more quantities and formulas.

```jldoctest formula
julia> @formulas module SimpleBlanchet2024
       import ..SimpleVocabulary: c, G, ν, x
       iscompatible(binary, approximation) = isnoneccentric(binary)
       @pn_expression ℱ =
           32c^5 / 5G * ν^2 * x^5 *
           @pn_expansion(1 + (-1247/336 - 35/12 * ν)x + 4π * x^(3/2))
       end;
```

The module imports from the vocabulary only the variables that its
formula uses.  Its domain is the binaries whose orbits are not
eccentric, which [`isnoneccentric`](@ref) tests.  A binary whose state
is a `SimpleOrbit` is in that domain, because a `SimpleOrbit` was
declared to be `NoneccentricOrbit`.

Next, we will set out what is entailed in our [`Approximation`](@ref)
— the PN orders at which series are truncated, the conventions in
which the numbers of a binary are read, and any values that need to be
given in place of formulas or "unknown" constants found in references.
The constructor for everyday use, [`PNApproximation`](@ref
PNApproximation(::NamedTuple, ::Pair...)), takes the PN order and any
replacements, and the package's default is used for each of the other
parts.

The orders of an approximation have names, so that some quantities can
be truncated at an order of their own.  For example, the dynamics may
be truncated at one order, and the waveform at another.  Our example
needs only `default`, which is the name of the order for every
quantity that does not have another order specified.  A single number,
as in `PNApproximation(1)`, becomes the `default` order.

With these, the flux can be evaluated at any order, and so can its
series.

```jldoctest formula
julia> using .SimpleVocabulary: M₁, v, ν, x

julia> using .SimpleBlanchet2024: ℱ

julia> ℱ(binary, PNApproximation(0)),
       ℱ(binary, PNApproximation(1)),
       ℱ(binary, PNApproximation(3//2))
(1.5271469093799572e-7, 1.1707745427535011e-7, 1.4042677172092576e-7)

julia> expansion(ℱ, binary, PNApproximation(3//2))
PNExpansion{3//2}((1.5271469093799572e-7)/c^0 + (-3.563723666264561e-8)/c^2 + (2.3349317445575628e-8)/c^3 + 𝒪(1/c^4))
```

Note that the expansion is given in *relative* powers of ``1/c``, and
is truncated at PN order 1.5.  At 0PN the value is the first term of
the series alone, at 1PN it is the sum of the first two, and at 1.5PN
it is the sum of all three.  The last call returns the series itself:
the coefficient of each power of ``1/c``, with the factor in front
multiplied into each.  The powers are counted from the leading term,
which has the *relative*power 0.  The term in ``x`` is the coefficient
of ``1/c^2``, and the term in ``x^{3/2}`` is that of ``1/c^3``.  The
series does not have a term in ``1/c``, and neither does the equation.

## Quantities

The symbols `ν`, `x`, and `ℱ` represent **quantities**.  A quantity is
a Julia object that stands for one physical quantity.  Like a Julia
[`Function`](@extref Julia :jl:type:`Core.Function`), it is the only
instance of a type of its own, so its type alone identifies it when
code is compiled.  Inside a formula, the name of a quantity stands for
its value.  Outside a formula, a quantity is called as a function of a
binary and an approximation, as in `ℱ(binary, PNApproximation(1))`.
The approximation may be left out whenever the value does not depend
on it, as in `ν(binary)`.

There are two kinds of quantity.  [`Quantity`](@ref) is the
supertype of both, and it is a subtype of [`Function`](@extref Julia
:jl:type:`Core.Function`), because a quantity is called as one.

* A [`Variable`](@ref), such as `ν` or `x`, has a value that does not
  depend on where any series is truncated.  It is defined with
  [`@variable`](@ref).
* A [`PNExpression`](@ref), such as `ℱ`, has a value that does depend
  on where a series is truncated.  It is defined with
  [`@pn_expression`](@ref).

The formula of a variable may name only other variables; an error is
raised otherwise.  That keeps the value of every variable independent
of the order.

## [Where a value comes from](@id formula-value)

Calling a quantity does not simply evaluate its formula.  Every call,
for either kind of quantity `q`, reaches one internal function,
`value(q, binary, approximation, reducer)`, which finds the value of
the quantity `q` in one of three places.

1. **The binary.**  `stored(q, binary)` returns the field of the
   state, or of the parameters, that has the name of `q`.  It returns
   `nothing` if there is not such a field.
2. **The approximation.**  `replacement(approximation, q)` returns
   what the approximation gives in place of the formula of `q`, or
   `nothing`.  What it gives is a number or another quantity, and
   `substituted` makes a value of either: a number is the value, and
   another quantity is evaluated by this same rule.
3. **The formula.**  `formulated` calls [`formula`](@ref), the
   function to which each definition adds a method.  The next section
   shows such a method.

The explicit formula is used only for a quantity that is neither
stored nor replaced.  A quantity that is both stored and replaced is
an error, because the two could give different values for it.  A call
of a quantity that does not have any of the three raises
[`MissingVariable`](@ref).

```jldoctest formula
julia> v(binary), M₁(binary)         # stored: `v` in the state, `M₁` in the parameters
(0.23, 0.6)

julia> ν(binary)                     # `ν` is not stored, so its formula is evaluated
0.24

julia> ν(binary, PNApproximation(1, ν => 0.2))  # `ν` is replaced
0.2
```

Because a stored value is used in place of the formula, a formula does
not depend on which numbers a binary stores.  The formula of `ν` names
`M`, for example.  For the binary above, the value of `M` is the sum
that its formula gives.  For a binary with a field named `M`, it would
be the number in that field, and the formula of `ν` would be the same.
Nor does a formula depend on whether a number is in the state or in
the parameters.  A replacement is how a coefficient that a paper
leaves open is supplied, and how one formula is used in place of
another.

A field is only read for a quantity of the state's
[`vocabulary`](@ref).  A paper may define a quantity of its own with
the name `ν`, in its own module, and that quantity is a different
object from the `ν` of the vocabulary.  `stored` compares the module
of the quantity with the vocabulary of the state, so a field named `ν`
is not read for the paper's quantity.

A call without an approximation, such as `ν(binary)`, is the same call
with a stand-in for one, [`NoApproximation`](@ref).  The stand-in does
not replace any quantity.  A call that needs something from an
approximation, such as an order, raises [`MissingApproximation`](@ref)
instead.  That is why `ν(binary)` returns a number and `ℱ(binary)`
does not.

```jldoctest formula
julia> ℱ(binary)
ERROR: MissingApproximation:
`ℱ` needs an approximation, and we do not assume one, so
it has to be called as `ℱ(binary, approximation)`.
See the docstring of `PNApproximation`.
[...]
```

Two parts of `value` are left for later sections.  Its last argument,
`reducer`, selects between the value and the series of a PN
expression, as described under [A value or a series](@ref
formula-reducer).  Its last statement converts the result to the
number type of the binary, as described under [Exact numbers](@ref
formula-exact).

## What a definition becomes

The definition `@pn_expression ℱ = …` expands to two things.  The
first is the quantity itself: a new type whose supertype is
`PNExpression`, and the one instance of that type, to which the name
`ℱ` is bound.  The second is the formula, as a method of
[`formula`](@ref) for that type.  The method for the flux is below.
It is tidied for reading, and it is not run: the names that the macro
generates are replaced by readable ones, and each quantity is shown
with its module in front.

```julia
function formula(::typeof(ℱ), binary::Binary, approximation, reducer)
    iscompatible(binary, approximation) || throw(
        IncompatibleBinary(:ℱ, SimpleBlanchet2024, typeof(binary), typeof(approximation)),
    )
    let G = SimpleVocabulary.G(binary, approximation),
        c = SimpleVocabulary.c(binary, approximation),
        x = SimpleVocabulary.x(binary, approximation),
        ν = SimpleVocabulary.ν(binary, approximation)

        32c^5 / 5G * ν^2 * x^5 *
        let context = Expanding(ℱ, binary, approximation)
            let x = SimpleVocabulary.x(binary, context),
                ν = SimpleVocabulary.ν(binary, context)

                reduced(
                    reducer,
                    1 + (-1247/336 - 35/12 * ν)x + 4π * (√x)^3,
                    context,
                )
            end
        end
    end
end
```

Six things can be read from it.

1. **The domain is checked first.**  The first statement calls the
   `iscompatible` function *of this module*, and raises
   [`IncompatibleBinary`](@ref) for a binary outside the domain.  A
   domain is required to depend only on the types of the binary and of
   the approximation, so that the check can be settled at compile
   time.
2. **The outer `let` gives each name its value.**  Each quantity that
   the formula uses is called on the binary, by the rule of the
   previous section, and its value is bound to its name.  So inside
   this `let` block, `G`, `c`, `x`, and `ν` just represent the values
   of those functions, rather than the functions themselves.
3. **Inside `@pn_expansion`, the names are bound again.**  There the
   method makes a *context*, an [`Expanding`](@ref), which takes the
   place of the approximation inside the expansion.  A quantity that
   is called with a context returns its *counted* value, which is the
   subject of the next section.  This is how `x` can be a number in
   the factor in front and count powers of ``1/c`` inside the series,
   although it is typed in the same way in both.
4. **A half-integer power is a whole power of a root.**  `x^(3/2)` has
   become the cube of `√x`.  The root of a term has half of the term's
   power of ``1/c``, so `x^(3/2)` has a whole power, as the next
   section explains.
5. **`reduced` ends the expansion.**  It receives the series that the
   arithmetic has built, and it sums that series or keeps it as
   separate terms, according to `reducer`.
6. **The rest is unchanged.**  The macro does not rewrite the
   arithmetic.  Calls to `+`, `*`, `/`, and `^` in the method are
   calls of functions like any others.  A formula is always in a
   formula's module, where those calls are not the standard Julia
   ones, but those of [`PNBase`](@ref), which are described under
   [Exact numbers](@ref formula-exact), and what they do depends on
   the types of their arguments.  The rest of this page is about those
   types.

A definition with `@variable` becomes a method in the same way.  Its
method does not take a reducer, because the formula of a variable
cannot contain an expansion.

## [Counting powers of 1/c](@id formula-counting)

The PN order of a term is half the power of ``1/c`` in it, relative to
the leading term of its series.  The package counts powers only inside
`@pn_expansion`.  Specifically, it counts them *as written*: a series
is not shifted so that its first term has the power 0.  (The idea here
is that some references may write only higher-order terms, to be added
to the series from another reference with the lower-order terms.)  The
factor in front of a series should therefore be left outside
`@pn_expansion`, so that the leading term inside has the power 0.  A
series at the PN order ``n`` then keeps the powers 0 through ``2n``,
inclusive.

Papers print their series in powers of ``x`` or ``v``, and the package
finds the powers of ``1/c`` from three lines of the vocabulary above.

```julia
@variable v::PNExpansionVariable{1}
@variable x::PNExpansionVariable{2} = v^2
@variable c::PNExpansionVariable{-1} = 1
```

A [`PNExpansionVariable`](@ref)`{N}` is a variable that stands for a
quantity with the power `N` of ``1/c`` in it.  The speed `v` is in
units of ``c``, so it has the power 1, and `x`, its square, has the
power 2.  The square root of `x` then has the power 1, so `x^(3/2)`,
which is the cube of that root in the method above, has the power 3.
The variable `c` has the power −1 and the value 1, so a formula may
have a `c` wherever its paper prints one.

Outside an expansion, these declarations do not change anything, and
each variable becomes just an ordinary number.  Inside an
`@pn_expansion`, such a variable becomes a **term**: a
[`PNTerm`](@ref), which is its value together with its power of
``1/c``.  The next example makes a context as the method above does,
and calls two quantities with it.

```jldoctest formula
julia> context =
           PostNewtonian.Expanding(ℱ, binary, PNApproximation(1));

julia> x(binary, context), ν(binary, context)
((0.0529)/c^2, 0.24)
```

`x` is counted as its value over ``c^2``.  On the other hand, `ν` was
defined without `PNExpansionVariable`, so it is just the same number
as before.

From here on, the arithmetic does the counting, and it can be tried
without a binary.  The next examples are a separate session, in which
`x`, `c`, and `v` are ordinary variables and not the quantities of the
vocabulary.  The first makes a term by hand: the term that `x` would
be if its value were 0.25, in a series that is truncated at 1PN.  The
first two parameters of the type of a term are the PN order at which
its series is truncated, as a rational, and its power of ``1/c``.

```jldoctest counting
julia> using PostNewtonian: PNTerm, PNExpansion, NoTerm

julia> x = PNTerm{1//1,2}(0.25)
(0.25)/c^2

julia> 3x, x^2
((0.75)/c^2, (0.0625)/c^4)

julia> series = 1 + 3x + 5x^2
PNExpansion{1//1}((1.0)/c^0 + (0.75)/c^2 + 𝒪(1/c^3))

julia> sum(series)
1.75
```

A product or a power of terms is a term, and the powers of ``1/c``
add.  A *sum* is a **series**, a [`PNExpansion`](@ref), and a series
keeps only the terms within its order.  At 1PN those are the powers 0
through 2, so the `5x^2` term, which has the power 4, is left out when
it is added.  `sum` adds the coefficients that are left, which gives
the value of the series.

A term by itself is never dropped, whatever its power, because a later
factor may lower the power.  The next example multiplies the last term
by `c^2`, which lowers its power to 2, and the term is then kept.

```jldoctest counting
julia> c = PNTerm{1//1,-1}(1);

julia> 1 + 3x + 5 * c^2 * x^2
PNExpansion{1//1}((1.0)/c^0 + (1.0625)/c^2 + 𝒪(1/c^3))
```

Series can also be multiplied and divided, and the result is a series
of the same order.

```jldoctest counting
julia> v = PNTerm{3//2,1}(0.5);

julia> (1 + v) / (1 - v)
PNExpansion{3//2}((1.0)/c^0 + (1.0)/c^1 + (0.5)/c^2 + (0.25)/c^3 + 𝒪(1/c^4))
```

The result is not the ratio of two numbers.  It is the series
``1 + 2v + 2v^2 + 2v^3 + \cdots`` with ``v = 0.5``, carried to the
power 3, which is the last power of a series at 1.5PN.

All of the counting is settled when the code is compiled, because the
orders and the powers are parameters of types.  The orders of an
approximation are a parameter of its type, so `PNApproximation(1)` and
`PNApproximation(3//2)` have different types.  The order passes from
there into the type of the context, `Expanding{O}`, and from the
context into the type of every term that a quantity returns.  The type
of a series also records which powers the series has.

```jldoctest counting
julia> typeof(series)
PNExpansion{1//1, Float64, Tuple{Float64, NoTerm, Float64}}
```

The tuple has an entry for each power of ``1/c`` from 0 up, and
[`NoTerm`](@ref) marks a power that the series lacks, which here is
the power 1.  Which terms an operation keeps is therefore known from
the types alone.  The coefficient of a dropped term is not used
afterward, so the compiler can remove the arithmetic that computes it.
At 1PN, for example, the last term of the flux is dropped where it is
added, and `4π` times the cube of `√x` need not be computed.  The
operations on those tuples are in
`src/arithmetic/truncated_series.jl`.  Each is a generated function,
such as [`series_product`](@ref), which writes the code for exactly
the terms that are present.

## [A value or a series](@id formula-reducer)

`reduced(reducer, series, context)` ends an expansion: it applies
`reducer` to the series that the arithmetic has built.  There are two
reducers.

* `sum` is the reducer when a value is asked for, as in `ℱ(binary,
  PNApproximation(1))`.  The expansion is then a number, the sum of
  the truncated series, and the factor in front multiplies that
  number.
* [`LinearSeries`](@ref) is the reducer when the series is asked for,
  with [`expansion`](@ref).  The expansion is then the series itself,
  in a wrapper, and the factor in front multiplies each of its
  coefficients.

The value and the series of a PN expression therefore come from one
method, which is called with a different last argument.  `ℱ(binary,
approximation)` is `value(ℱ, binary, approximation, sum)`, and
`expansion(ℱ, binary, approximation)` is the same call with
`LinearSeries`, with the wrapper removed from the result.

When the series is asked for, an expansion returns a `LinearSeries`,
and the rest of the formula operates on that.  A `LinearSeries`
accepts only the operations that keep the sum of the series equal to
the value of the formula, such as adding two of them, or multiplying
or dividing one by a number.  A formula such as `1 / @pn_expansion(…)`
therefore has a value but not a series, and `expansion` raises an
error for it.

## A series inside a series

A formula may also name a PN expression inside an expansion.  The name
then stands for the *series* of that expression, and not for its
value, so that the series are combined as one series and truncated
once.  The next example defines a short series, `a`, and squares it
inside an expansion and outside one.

```jldoctest formula
julia> @formulas module Nested
       import ..SimpleVocabulary: x
       iscompatible(binary, approximation) = true
       @pn_expression a = @pn_expansion(1 + x)
       @pn_expression inside = @pn_expansion(a * a)
       @pn_expression outside = a * a
       end;

julia> Nested.inside(binary, PNApproximation(1)),
       Nested.outside(binary, PNApproximation(1))
(1.1058, 1.10859841)

julia> expansion(Nested.inside, binary, PNApproximation(1))
PNExpansion{1//1}((1.0)/c^0 + (0.1058)/c^2 + 𝒪(1/c^3))
```

In `outside`, each `a` is a number, ``1 + x``, and the product of the
two numbers includes ``x^2``.  In `inside`, each `a` is a series, and
the product is another series at 1PN, ``1 + 2x``, from which the term
in ``x^2`` is dropped.  The same difference distinguishes two familiar
ways of evolving an orbit: TaylorT1 divides the flux by the derivative
of the binding energy as two numbers, and TaylorT4 expands that ratio
as one series, as `(1 + v) / (1 - v)` was expanded above.  The
package's own flux, [`ℱ`](@ref PostNewtonian.ℱ), is also made inside
one expansion, which names the fluxes of different papers so that
their series are added term by term.

In all, a name inside an expansion stands for one of three things.
Which one is determined by the type of the quantity, in the internal
function `counted`.

| The name of | Stands for |
| :-- | :-- |
| a quantity with a declared power of ``1/c``, such as `x` | a term of that power, whose coefficient is the value of the quantity |
| a PN expression without a declared power, such as `a` | its series, which is obtained as `expansion` obtains it |
| any other variable, such as `ν` | its value, as a plain number |

A power is declared by the type of a variable, as for `x`.  A PN
expression that is used as an expansion parameter, such as ``γ = G M /
(r c^2)``, is given its power with a method of [`c⁻¹exponent`](@ref).
An expansion that does not name anything of the first two kinds is an
error, because it could not be truncated at any order.

One order governs an entire expansion.  The context is made with the
order at which the outer expression is truncated, and everything that
is named inside is evaluated at that order.  The series of an inner
expression is therefore truncated where the outer one is, and not at
the order that the approximation gives for the inner expression by
itself, if they differ.

The factor in front of an inner expression is multiplied into its
series, and it is not counted, as before.  A contribution that begins
at a higher order than the sum that it joins is therefore placed there
with a power of `c`, as in `Paper.ℱ / c^10` for a tidal term of the
flux, which begins at 5PN.

A PN expression whose formula doesn't have an expansion, such as a
leading term that a paper prints without a series, stands for a
series of one term, of power 0, and it is placed in the same way.  The
precession of a spin, [`Ω⃗ᵪ₁`](@ref PostNewtonian.Ω⃗ᵪ₁), adds the
spin–spin term of Kidder (1995) as `Kidder1995.Ω⃗₁ₛₛ / c`, because that
term begins one power of `v` after the first term of the series of
Bohé et al. (2012).  The package's own expressions place a paper's
terms by hand like this in only two cases: a contribution to another
quantity, such as the rates of absorption at the horizons, which join
the flux 2.5PN after its first term, and a formula that its paper
doesn't print as a series, such as Kidder's.  The reason for each
such placing is given beside it.

## [Exact numbers](@id formula-exact)

In standard Julia, `-1247/336` is a `Float64`, which is rounded as
soon as it is computed; similarly with `4*π`, `√2`, etc.  A formula
module is a [`baremodule`](@extref Julia :jl:keyword:`baremodule`),
though; in a `baremodule`, the functions `/`, `*`, and `√` (along with
almost all others) are not defined.  However, `@formulas` begins
the module with `using PostNewtonian.PNBase` instead, so `+`, `-`,
`*`, `/`, and `^` in a formula are the functions of the module
[`PNBase`](@ref), which keep an exact number exact.

```jldoctest formula
julia> @formulas module Numbers
       iscompatible(binary, approximation) = true
       coefficient = -1247/336
       four_pi = 4π
       area(r) = 4π * r^2
       end;

julia> Numbers.coefficient, Numbers.four_pi
(-1247//336, *(4, π))

julia> Numbers.area(0.5), Numbers.area(0.5f0)
(3.141592653589793, 3.1415927f0)
```

Without this special treatment, `4π` would be a `Float64`,
multiplication by `0.5f0^2` (a `Float32`) would have promoted it to a
`Float64`, and the result would have been exactly the same in the two
cases.  This is a problem when we want either lower or higher
precision — and generally leaves us concerned that more complicated
numbers like `Dual`s may not be tracked correctly.

`PNBase` sorts each operand of an operation into one of three kinds.

* A *closed* number is an integer or a rational.  Arithmetic on two of
  them is already exact and gives an integer or a rational.
* An *open* number is exact, but the machine cannot represent it
  exactly: an irrational constant, such as `π`, or the result of an
  operation on exact numbers that is not a rational, such as `4π` or
  `√2`.  It is kept as a recipe, a [`PNBase.Exact`](@ref), which is an
  operation together with its exact arguments.  The product `4π`
  becomes the `Exact` recipe `*(4, π)`.
* An *inexact* number is everything else: a number that has been
  computed already from a binary, term, or series.

When an exact number operates with an inexact one,
[`PNBase.inexact`](@ref) evaluates the exact one in the number type of
the other, which [`numbertype`](@ref) gives, and Julia's own operation
is then applied to the two.  (An integer is left as it is, because
Julia's operations take one exactly.)  In the example, `area`
evaluates `4π` as a `Float64` for one argument and as a `Float32` for
the other.  One line of source therefore serves every type of number,
with each constant computed in the precision of that type.  For a type
such as `Float64`, the compiler may do that evaluation once, when the
code is compiled.

A formula that never operates with an inexact number, such as `G = 1`,
returns an exact number.  The last statement of `value` therefore
converts its result to the number type of the binary, with
`PNBase.inexact`.

By default, a decimal literal anywhere in a formula module is an
error, so that a coefficient is not rounded by accident.  In some
cases, papers may actually provide approximate constants as decimals;
in this case, marking them as [`@decimals`](@ref) allows them.

## [Where each piece is](@id formula-index)

The example flux does not use everything that a formula may contain,
such as a family of quantities with indices, or a name with a module
in front.  The functions for those are in the tables below as well.

The arithmetic is in `src/arithmetic/`, and it does not refer to a
binary anywhere.

| Name | What it is |
| :-- | :-- |
| [`PNBase`](@ref) | The arithmetic of a formula module, which keeps exact numbers exact. |
| [`PNBase.Exact`](@ref) | An exact number that the machine cannot represent, kept as a recipe. |
| [`PNBase.inexact`](@ref) | An exact number, evaluated in a given number type.  For a type for which `isbitstype` is true, the evaluation is marked as foldable, with `Base.@assume_effects`, so that the compiler may do it once. |
| [`numbertype`](@ref) | The real number type in which a computation with a value is carried out. |
| [`PNTerm`](@ref) | One term of a series: a coefficient and its power of ``1/c``. |
| [`PNExpansion`](@ref) | A truncated series, as a tuple of coefficients. |
| [`NoTerm`](@ref) | The mark of a power that a series lacks. |
| [`series_product`](@ref) and the other `series_` functions | The operations on tuples of coefficients, as generated functions. |
| [`terms`](@ref) | Part of a series, selected by PN orders, as in `terms(Paper.E, 3, 4)` for 3PN through 4PN.  It is how some orders of a quantity are taken from one paper and the rest from another. |

The quantities, and the rule that gives a quantity its value, are in
`src/formulas/quantity_types.jl`.

| Name | What it is |
| :-- | :-- |
| [`Quantity`](@ref) | The supertype of every quantity. |
| [`Variable`](@ref), [`PNExpression`](@ref) | The two kinds of quantity. |
| [`PNExpansionVariable`](@ref) | A variable with a declared power of ``1/c``. |
| `value` | The rule that gives a quantity its value: stored, replaced, or given by a formula. |
| `stored` | The value that a binary stores for a quantity, or `nothing`. |
| [`vocabulary`](@ref) | The module of the quantities that the fields of a state store. |
| `replacement` | What an approximation gives in place of the formula of a quantity, or `nothing`. |
| `substituted` | The value of a replacement, which is a number or another quantity. |
| `formulated` | The call of `formula`, with a reducer for a PN expression and without one for a variable. |
| [`formula`](@ref) | The function to which each definition adds a method. |
| [`NoApproximation`](@ref) | The stand-in for an approximation in a call without one. |
| `truncation` | The PN order at which an expression is truncated: the order that the approximation has under the expression's [`order_name`](@ref), or else under `default`.  Under [`TruncateIncomplete`](@ref), it is at most the [`complete_order`](@ref) of the expression, which is the order through which the expression is completely known. |
| [`Expanding`](@ref) | The context that takes the place of the approximation inside an expansion.  Its type has the order of the expansion as a parameter, and it contains the approximation, set to that one order by [`atorder`](@ref). |
| `counted` | What a quantity gives when it is called with a context: a term, a series, or a number. |
| [`c⁻¹exponent`](@ref) | The power of ``1/c`` that is declared for a quantity. |
| `reduced` | The end of an expansion, where the series is summed or kept. |
| [`LinearSeries`](@ref) | The wrapper in which a series is kept, for which only linear operations are defined. |
| [`expansion`](@ref) | The series of a PN expression. |
| [`Family`](@ref) | A family of quantities with indices, such as the modes `H[ℓ, m]` of a waveform.  A member, such as `H[2, 2]`, is a quantity whose type has the indices as parameters, so its formula is found by dispatch. |

The macros are in `src/formulas/definitions.jl` and
`src/formulas/modules.jl`.

| Name | What it is |
| :-- | :-- |
| [`@variable`](@ref), [`@pn_expression`](@ref) | The definitions of the two kinds of quantity. |
| [`@pn_expansion`](@ref) | The mark of a series inside a formula.  `@pn_expression` reads it, and it is an error anywhere else. |
| `Definition` | The parts of one definition as they were typed, such as the name, any indices, and the formula. |
| `definition` | Everything that a definition expands to. |
| `isformulamodule` | Whether a module is a formula module, which is where a definition has to be. |
| `declaration` | The type of a new quantity, and its one instance. |
| `method` | The method of `formula` that a definition writes, with its check of the domain and its outer `let`. |
| `translated` | The formula as it is evaluated, with its powers and its expansions rewritten. |
| `Reading` | What is known while a formula is translated, such as the quantities that it has named so far. |
| `bindings` | The assignments of a `let`, which give each quantity that was named its value. |
| `named` | In a method that a macro wrote, the value of a name with a module in front or with indices, such as `Blanchet2024.ℱ` or `H[2, 2]`.  A bare name is resolved when the macro is expanded, and a name of these two kinds when the code runs. |
| `called` | In such a method, a quantity that is called on another binary, as in `ℱ(aligned(binary))`, under the same approximation. |
| `exact` | The check that raises an error for a decimal literal. |
| [`@formulas`](@ref) | The macro that makes a formula module. |
| `prelude` | What a formula module has in place of `using Base`. |
| `checked` | The check of one statement of a formula module. |
