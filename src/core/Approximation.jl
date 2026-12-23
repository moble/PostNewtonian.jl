# `Approximation`, which encapsulates every choice that the physics does not fix, and its
# subtype `PNApproximation`.

"""
    Approximation

Choices about how to implement and interpret the results of a post-Newtonian calculation.

This includes the orders at which series are truncated, the conventions in which the numbers
of a [`Binary`](@ref) are read, and the values of the symbols that the literature leaves
open.

A binary is meant to be just a set of numbers with names, independent of interpretation.  A
[`Scheme`](@ref) contains an approximation, and a PN expression is evaluated under one, as
in `ℱ(binary, approximation)`.  There is one subtype for each family of schemes, and
[`PNApproximation`](@ref) is that of the post-Newtonian schemes.

A new subtype should implement methods for [`orders`](@ref), [`coordinates`](@ref),
[`spin_variables`](@ref), [`incomplete`](@ref), [`replacements`](@ref), and
[`atorder`](@ref).
"""
abstract type Approximation end

# An approximation is one value in broadcasting, as in `q.(trajectory, approximation)`.
Base.broadcastable(approximation::Approximation) = Ref(approximation)

"""
    Coordinates

The coordinates in which the numbers of a binary are read: [`Harmonic`](@ref) or
[`ADM`](@ref).  They are a convention of an [`Approximation`](@ref).

Each is tested in a domain by its predicate, [`isharmonic`](@ref) or [`isadm`](@ref), and a
new subtype needs a predicate as well.
"""
abstract type Coordinates end

"""
    Harmonic()

Harmonic coordinates, which are the package's default [`Coordinates`](@ref).

They are defined by the condition ``∂_μ h^{αμ} = 0`` on the "gothic" metric deviation
``h^{αβ}``, as in Eq. (50) of [Blanchet2024](@cite).
"""
struct Harmonic <: Coordinates end

"""
    ADM()

The coordinates of the Arnowitt–Deser–Misner Hamiltonian formulation, as
[`Coordinates`](@ref).

They are defined by the conditions ``g_{ij} = Ψ^4 δ_{ij} + h^{TT}_{ij}`` and ``π^{ii} = 0``
on the spatial metric and its conjugate momentum.  These are the conditions of Eq. (4.22) of
[ArnowittEtAl1962](@cite), under which the metric is isotropic apart from its
transverse-traceless part, and Sec. II of [JaranowskiSchafer2013](@cite) gives them in the
form written here, in ``d`` dimensions.  The Hamiltonians of the conservative dynamics are
derived in them.  For bodies without spin, the positions
differ from those in [`Harmonic`](@ref) coordinates from 2PN order on, by the contact
transformation of Eq. (344) of [Blanchet2024](@cite), which follows
[DeAndradeEtAl2000](@cite).
"""
struct ADM <: Coordinates end

"""
    SpinVariables

The variables in which the spins of a binary are read, which are the spin supplementary
condition together with the choice of spin vector: [`ConservedNormCovariant`](@ref) or
[`CanonicalNewtonWigner`](@ref).  They are a convention of an [`Approximation`](@ref).

Each is tested in a domain by its predicate, [`isconservednormcovariant`](@ref) or
[`iscanonicalnewtonwigner`](@ref), and a new subtype needs a predicate as well.
"""
abstract type SpinVariables end

"""
    ConservedNormCovariant()

Spins of conserved norm under the covariant spin supplementary condition, which are the
package's default [`SpinVariables`](@ref).

The covariant condition, due to Tulczyjew, is ``S^{αβ} p_β = 0``, Eq. (576) of
[Blanchet2024](@cite).  The spin vector is the one built from the spin tensor so that its
Euclidean norm is constant, Eq. (582) there.  Sec. II A of [BoheEtAl2012](@cite) gives the
construction, and Sec. II C of [BoheEtAl2015](@cite) uses it with the terms quadratic in the
spins.  The results in harmonic coordinates are written in these spins.
"""
struct ConservedNormCovariant <: SpinVariables end

"""
    CanonicalNewtonWigner()

Canonical spins under the Newton–Wigner spin supplementary condition, as
[`SpinVariables`](@ref).

These are the spin variables of the Hamiltonians of the ADM formulation.  Canonical
variables for a spinning body can be achieved only under the Newton–Wigner condition, as the
introduction of [SteinhoffEtAl2008a](@cite) explains; that paper brings spinning bodies into
the ADM formulation.  The condition is Eq. (2.7) of [Steinhoff2011](@cite), which calls it
the canonical spin supplementary condition, and the Poisson brackets of the spin that
results are in Eq. (2.19) there.

The norm of these spins is conserved as well, and equal to that of the
[`ConservedNormCovariant`](@ref) spins, from which they differ by a rotation that depends on
the positions, the momenta, and the spins.  Appendix A of [BoheEtAl2012](@cite)
gives that rotation for the terms linear in the spins, and Appendix D of
[BoheEtAl2015](@cite) for the quadratic ones.
"""
struct CanonicalNewtonWigner <: SpinVariables end

"""
    IncompleteOrders

The rule for an order at which an expression is only partly known: [`KeepIncomplete`](@ref)
or [`TruncateIncomplete`](@ref).
"""
abstract type IncompleteOrders end

"""
    KeepIncomplete()

The rule under which an order at which an expression is only partly known contributes every
term that is known.  It is the default of the [`IncompleteOrders`](@ref).
"""
struct KeepIncomplete <: IncompleteOrders end

"""
    TruncateIncomplete()

The rule under which each of the package's expressions stops at its [`complete_order`](@ref)
where the order of the approximation is higher.  It is the alternative among the
[`IncompleteOrders`](@ref).
"""
struct TruncateIncomplete <: IncompleteOrders end

"""
    PNApproximation(orders, coordinates, spin_variables, incomplete, replacements)

The [`Approximation`](@ref) of the post-Newtonian schemes.  It has four parts.

  - `orders` is a named tuple of PN orders, as in `(default=7//2, waveform=3)`.  The series
    of a quantity is truncated at the order that the [`order`](@ref) function gives for it:
    the order that the quantity names, or the one named `default` where the tuple lacks that
    name, or every known term where it lacks both.  A series that is evaluated inside the
    series of another quantity is truncated at the order of the outer quantity.  For
    example, a mode of a paper that is evaluated inside `h` is truncated at the order of
    `h`, so that `h` loses no terms where the two orders differ.  Any names are accepted,
    and an empty tuple keeps every known term of every quantity.  An order is an integer, a
    rational, or a number such as `3.5`, and it has to be a multiple of one half that is not
    negative.  `Inf` is the order of every known term.  Each order is stored as a rational,
    and the named tuple is a parameter of the type, so truncation is settled when the code
    is compiled.
  - `coordinates` and `spin_variables` are the conventions in which the numbers of a binary
    are read: a [`Coordinates`](@ref) and a [`SpinVariables`](@ref).
  - `incomplete` is the rule for an order at which an expression is only partly known: an
    [`IncompleteOrders`](@ref).
  - `replacements` is a tuple of pairs, each of which gives a quantity a value, as in `a₆ᶜ¹
    => -239`.  The value is a number or another quantity.  This is how a coefficient that a
    paper leaves open or a gauge constant is supplied, and how a formula is replaced by
    another.  A quantity can be replaced only once, so a second pair with the same key
    raises an `ArgumentError`.

In this form, every part is stated rather than assumed.  In the form for everyday use,
`PNApproximation(orders, replacements...; coordinates, spin_variables, incomplete)`,
whatever is left out takes the package's default, and that includes a default value for each
symbol that the literature leaves open.  That form is defined beside those defaults, in
`pn_expressions/choices.jl`, and has a [docstring of its own](@ref
PNApproximation(::NamedTuple, ::Pair...)).
"""
struct PNApproximation{
    O,C<:Coordinates,S<:SpinVariables,I<:IncompleteOrders,R<:Tuple{Vararg{Pair}}
} <: Approximation
    coordinates::C
    spin_variables::S
    incomplete::I
    replacements::R

    function PNApproximation(
        orders::NamedTuple,
        coordinates::C,
        spin_variables::S,
        incomplete::I,
        replacements::R,
    ) where {C<:Coordinates,S<:SpinVariables,I<:IncompleteOrders,R<:Tuple{Vararg{Pair}}}
        names = keys(orders)
        rationals = map(names, values(orders)) do name, order
            order == Inf && return typemax(Rational{Int})
            half_integer = isinteger(order) || isinteger(order - 1//2)
            (0 ≤ order ≤ typemax(Int) && half_integer) || throw(
                ArgumentError(
                    "\nThe order named `$name` should be `Inf` or a non-negative\n" *
                    "multiple of 1/2.\n" *
                    "Got $order.\n" *
                    "See the docstring of `PNApproximation`.",
                ),
            )
            return Rational{Int}(order)
        end
        O = NamedTuple{names}(rationals)
        key = repeated(replacements...)
        key === nothing || throw(
            ArgumentError(
                "\nAn approximation can replace each quantity only once,\n" *
                "but this one is replaced more than once.\n" *
                "Got `$(repr(key))`.\n" *
                "See the docstring of `PNApproximation`.",
            ),
        )
        return new{O,C,S,I,R}(coordinates, spin_variables, incomplete, replacements)
    end

    # The orders are the parameter here, as rationals already, and are not checked.
    function PNApproximation{O}(
        coordinates::C, spin_variables::S, incomplete::I, replacements::R
    ) where {O,C<:Coordinates,S<:SpinVariables,I<:IncompleteOrders,R<:Tuple{Vararg{Pair}}}
        return new{O,C,S,I,R}(coordinates, spin_variables, incomplete, replacements)
    end
end

# The first key that is given twice among the pairs of replacements, or `nothing`.
@inline repeated() = nothing
@inline function repeated(pair::Pair, rest::Pair...)
    any(other -> other.first === pair.first, rest) && return pair.first
    return repeated(rest...)
end

"""
    orders(approximation)

The orders that an [`Approximation`](@ref) names, as a named tuple of rationals, such as
`(default = 7//2, waveform = 3//1)`.  The order of every known term is `1//0`.
[`order`](@ref) is the function that says where a series is truncated.
"""
orders(::PNApproximation{O}) where {O} = O

"""
    order(approximation, name::Symbol)
    order(approximation, q)

The PN order at which an approximation truncates the series that go by the name `name`, or
the series of the quantity `q`, as a rational.

The PN order of a term is half the power of `1/c` in it, counted from the leading term of
its series.  The answer is the first of these that exists: the order of that name among the
[`orders`](@ref) of the approximation; the order named `default` among them; and `1//0`,
which is the order of every known term.  For a quantity, the name is
[`order_name`](@ref)`(q)`.  The answer follows from the types of the arguments, so it is
known when the code is compiled, and asking for it costs nothing when the code runs.

At the order `1//0`, a ratio or a reciprocal of series is carried to the highest power that
is present in its operands, because such a series has infinitely many terms.
"""
function order(approximation::Approximation, name::Symbol)
    named = orders(approximation)
    haskey(named, name) && return named[name]
    return get(named, :default, typemax(Rational{Int}))
end
order(approximation::Approximation, q::Function) = order(approximation, order_name(q))

"""
    order_name(q)

The name of the order at which the series of the quantity `q`, or of the members of the
family `q`, are truncated, which is `:default` unless another is declared.

Another name is declared with [`@order_name`](@ref), for one quantity or — as in
`@order_name h = :waveform` — for a family, so that the modes of the strain can be truncated
at an order of their own.  A member of a family has the name of its family, unless one is
declared for the member itself.
"""
order_name(::Function) = :default

"""
    @order_name q = name

Declare that the series of the quantity `q`, or of every member of the family `q`, are
truncated at the order named `name`, as in `@order_name h = :waveform`.  The declaration is
the method `order_name(::typeof(q)) = name` of [`order_name`](@ref).
"""
macro order_name(declaration)
    Meta.isexpr(declaration, :(=), 2) || throw(
        ArgumentError(
            "\nAn order name is declared as `@order_name q = :name`.\n" *
            "Got `@order_name $declaration`.\n" *
            "See the docstring of `@order_name`.",
        ),
    )
    q, name = declaration.args
    return :($(@__MODULE__).order_name(::typeof($(esc(q)))) = $(esc(name)))
end

"""
    coordinates(approximation)

The [`Coordinates`](@ref) in which an approximation reads the numbers of a binary.

A formula module whose formulas depend on the coordinates names them in its domain through
their predicate, as in [`isharmonic`](@ref)`(approximation)`.
"""
coordinates(approximation::PNApproximation) = approximation.coordinates

"""
    isharmonic(approximation)

Whether an approximation reads the numbers of a binary in [`Harmonic`](@ref) coordinates.
"""
isharmonic(approximation) = coordinates(approximation) isa Harmonic

"""
    isadm(approximation)

Whether an approximation reads the numbers of a binary in [`ADM`](@ref) coordinates.
"""
isadm(approximation) = coordinates(approximation) isa ADM

"""
    spin_variables(approximation)

The [`SpinVariables`](@ref) in which an approximation reads the spins of a binary.

A formula module whose formulas depend on the spin variables names them in its domain
through their predicate, as in [`isconservednormcovariant`](@ref)`(approximation)`.
"""
spin_variables(approximation::PNApproximation) = approximation.spin_variables

"""
    isconservednormcovariant(approximation)

Whether an approximation reads the spins of a binary as [`ConservedNormCovariant`](@ref)
spins.
"""
function isconservednormcovariant(approximation)
    return spin_variables(approximation) isa ConservedNormCovariant
end

"""
    iscanonicalnewtonwigner(approximation)

Whether an approximation reads the spins of a binary as [`CanonicalNewtonWigner`](@ref)
spins.
"""
function iscanonicalnewtonwigner(approximation)
    return spin_variables(approximation) isa CanonicalNewtonWigner
end

"""
    incomplete(approximation)

The [`IncompleteOrders`](@ref) of an approximation, which is its rule for an order at which
an expression is only partly known.
"""
incomplete(approximation::PNApproximation) = approximation.incomplete

"""
    replacements(approximation)

The replacements of an approximation, as a tuple of pairs.  Each pair gives a quantity a
value in place of its formula, or where it has none, and the value is a number or another
quantity.
"""
replacements(approximation::PNApproximation) = approximation.replacements

"""
    atorder(approximation, Val(order))

The approximation that differs from `approximation` only in its orders: it truncates every
series at the PN order `order`, which is a `Rational{Int}`.

The formula of a PN expression is evaluated under such an approximation.  Whatever that
formula evaluates is then truncated at the same order, so a series that is evaluated inside
the series of another quantity is truncated at the order of the outer one.
"""
function atorder(approximation::PNApproximation, ::Val{O}) where {O}
    return PNApproximation{(default=O,)}(
        approximation.coordinates,
        approximation.spin_variables,
        approximation.incomplete,
        approximation.replacements,
    )
end

"""
    approximation(scheme)
    approximation(trajectory)
    approximation(waveform)

The [`Approximation`](@ref) that a scheme holds, under which a trajectory evolved, or under
which the modes of a waveform were computed.  The last is always that of the waveform's
trajectory.
"""
function approximation end
