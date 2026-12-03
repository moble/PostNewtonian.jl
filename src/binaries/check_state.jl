# `required_variables` and `check_state`, the contract of a state type.

"""
    required_variables(trait)

The variables that have to be computable from any state type with the given trait, either
stored explicitly or just via a formula.

The trait can be any of the ones returned by [`spin_trait`](@ref) and [`orbit_trait`](@ref).
A state on a precessing orbit, for example, supplies the frame rotor, which a state with
aligned spins may compute from the orbital phase where a state with generic spins stores it.
"""
function required_variables end

"""
    check_state(S)

A list of the ways in which the state type `S` fails the contract of a
[`BinaryState`](@ref), which is empty for a type that keeps it.

Five things are checked: the traits and the predicates are constants when the code is
compiled; every variable that the traits require evaluates and is type-stable; every field
is a quantity of the shared vocabulary; the type survives a change of number type; and a
state of `Float64` is `isbits`, and its variables allocate nothing.  The test item beside
the definition of a state type is `@test isempty(check_state(S))`.
"""
function check_state end
