# The quantities and the rule that gives a quantity its value.

"""
    PNFunction <: Function

The abstract type of every quantity: an object that stands for one physical quantity, such
as `ν`, `x`, or `ℱ`, and is called as a function of a binary — and possibly approximation.

There are two kinds.  The value of a [`Variable`](@ref) does not depend on where any series
is truncated, and the value of a [`PNExpression`](@ref) does.  A quantity is the sole
instance of a type of its own, made by [`@variable`](@ref) or [`@pn_expression`](@ref), or
it is made from other quantities, as a [`Derivative`](@ref) is.

Every quantity `q` is called in the same ways.

  - `q(binary, approximation)` gives its value, and every quantity can be called in this
    way.  `q(binary)` is acceptable whenever the approximation is not needed, but it raises
    [`MissingApproximation`](@ref) otherwise.
  - `q(state)` and `q(state, approximation)` take a state by itself as a binary of which
    nothing else is known.
  - `q(trajectory)` gives its value at each step of a trajectory, and `q(waveform)` at each
    of the times of a waveform, under the approximation that the trajectory retains.  No
    other approximation can be given.  To evaluate each binary under another, broadcast over
    the trajectory, as in `q.(trajectory, approximation)`.
  - A tuple, a named tuple, or an array of quantities is called as one, and gives the
    collection of what each of them gives.

The value of a quantity on a binary is determined by the following rules, in order:

 1. If the binary stores a value for the quantity in its state, that value is the answer.
 2. Otherwise, if the binary stores a value for the quantity in its parameters, that value
    is the answer.
 3. Otherwise, if the approximation has a replacement for the quantity, that replacement is
    the answer.  Any quantity may be replaced, a variable as well as a PN expression.
 4. Otherwise the formula of the quantity is evaluated: the one written for this kind of
    binary if there is one, and the general one if not.
 5. Where none of these applies, the call raises [`MissingVariable`](@ref).

*However*, if the quantity is only defined in a reference module — rather than the shared
vocabulary, `PNVariables` — and a binary happens to store a value with the same name, that
value is *not* taken directly from the binary.  The reason is that the reference module may
use a different definition of the quantity than the shared vocabulary.
"""
abstract type PNFunction <: Function end

"""
    Variable <: PNFunction

A quantity whose value does not depend on where any series is truncated, such as `ν` or
`x`.

The value is a number that the binary stores, that an approximation supplies, or that a
formula gives from other variables.  A variable is defined with [`@variable`](@ref) and
called as `ν(binary)`.  One that an approximation supplies, such as a coefficient that a
paper leaves open, is called as `a₆ᶜ¹(binary, approximation)`.  The formula of a variable
may name only other variables — no PN expressions — so that its value is independent of
every order.
"""
abstract type Variable <: PNFunction end

"""
    PNExpansionVariable{N} <: Variable

A variable that stands for a quantity with the power `N` of `1/c` in it.

Orders are counted by powers of `1/c`.  Inside [`@pn_expansion`](@ref), a variable of this
type is counted as its value over `c^N`, so `v`, which has `N = 1`, is counted as `v/c`, and
`x`, which has `N = 2`, as `x/c^2`.  The variable `c` itself has `N = -1` and the value 1.
Everywhere else, such a variable is an ordinary number.  A module declares an expansion
variable of its own in the same way, as in `@variable ε::PNExpansionVariable{1} = 1`.
"""
abstract type PNExpansionVariable{N} <: Variable end

"""
    PNExpression <: PNFunction

A quantity whose value depends on where a series is truncated: a truncated series, or
anything computed from one.

A PN expression is defined with [`@pn_expression`](@ref) and called as `ℱ(binary,
approximation)`, which gives its value.  [`expansion`](@ref) gives its series.  Called with
no approximation, it returns the value that the binary stores for it, if there is one, and
raises [`MissingApproximation`](@ref) otherwise, because no approximation is assumed.
"""
abstract type PNExpression <: PNFunction end

"""
    expansion(q, binary, approximation)

The series of the PN expression `q`, as a truncated series in `1/c` whose sum is the value
`q(binary, approximation)`.

A series exists only where the formula of `q` is linear in its expansions, as a factor times
one [`@pn_expansion`](@ref) is.  For any other formula, such as one over an expansion, this
raises an error, because no series has that sum.
"""
function expansion end

"""
    terms(q, first, last)

Inside [`@pn_expansion`](@ref), the terms of the series of `q` from the PN order `first`
through the PN order `last`, inclusive.  The orders are counted, starting from 0, from the
leading term of the series, as [`order`](@ref) is.

This is how the package takes part of a series from a paper that prints more of it, so that
no term is added twice.  For example, `terms(Paper.E, 5, 6)` for the binding energy `E` of a
module `Paper` takes the 5PN, 5.5PN, and 6PN terms.  A half-integer order is written as a
ratio, as in `terms(q, 3 / 2, 5 / 2)`.
"""
function terms end

"""
    c⁻¹exponent(q)

The power of `1/c` that the quantity `q` stands for, where it declares one.

A [`PNExpansionVariable`](@ref) declares its power in its type.  A PN expression that papers
use as an expansion parameter declares it with a method of this function, as in
`c⁻¹exponent(::typeof(γₚₙ)) = 2`, because `γₚₙ` stands for `G M / (r c^2)`.  A quantity that
declares a power is counted with it inside [`@pn_expansion`](@ref).
"""
function c⁻¹exponent end

"""
    complete_order(q, spin_trait, orbit_trait)

The PN order through which the package's expression `q` is completely known, for binaries
of the given traits, counted from the leading term as [`order`](@ref) is.

It is declared beside the assembly of each of the package's expressions, as in
`complete_order(::typeof(ℱ), ::Type{<:AlignedSpins}, ::Type{<:Circular}) = 4`, and a
declaration for a trait holds for every narrower trait that has none of its own.  Under
[`TruncateIncomplete`](@ref), an expression stops at this order.
"""
function complete_order end
