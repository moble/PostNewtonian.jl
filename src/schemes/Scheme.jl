# `Scheme`, a way of turning the formulas into the rate of change of a binary, and
# `check_scheme`, the contract of a scheme.

"""
    Scheme

A way of turning the formulas into the rate of change of a binary.

A scheme holds an [`Approximation`](@ref), and with it the interpretation of the numbers of
a [`Binary`](@ref).  It does not refer to the ODE solver.  A new scheme should supply three
functions and a test:

  - [`approximation`](@ref)`(scheme)`.
  - [`tangent`](@ref)`(binary, scheme)`.
  - [`termination`](@ref)`(binary, tangent, scheme)`.
  - A test item beside its definition that calls [`check_scheme`](@ref).
"""
abstract type Scheme end

"""
    tangent(binary, scheme)

The rate of change of each number that the state of `binary` stores, under `scheme`.

It is returned in the layout of the state, because the solver adds it to one, so its field
`v` holds the rate of change of `v`, etc.
"""
function tangent end

"""
    termination(binary, tangent, scheme)

Named numbers, each of which is positive while the evolution of `binary` under `scheme` may
continue.

They are checked after each step, with the [`tangent`](@ref) that the solver already has,
and the name of the one that ends an evolution is what [`terminated_by`](@ref) reports.  A
scheme includes the conditions that any binary must satisfy, such as positive masses, and
adds its own.
"""
function termination end

"""
    scheme(trajectory)
    scheme(waveform)

The [`Scheme`](@ref) under which a trajectory evolved.
"""
function scheme end

"""
    check_scheme(S)

A list of the ways in which the scheme type `S` violates the contract of a [`Scheme`](@ref),
which is empty for a type that upholds it.
"""
function check_scheme end
