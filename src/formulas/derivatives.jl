# `Derivative` and `rate`, the two derivatives of a quantity, which share one mechanism.

"""
    Derivative(q, variable)

The partial derivative of the quantity `q` with respect to a variable that the state stores,
with the other stored numbers held fixed.

The result is itself a quantity, with a value and a series, so it is named as any other is,
as in `const ℰ′ = Derivative(ℰ, v)`.  If the state does not store the variable, this
produces an error.
"""
function Derivative end

"""
    rate(q, binary, approximation, direction)

The derivative of the quantity `q` along a direction in the space of states, which is given
in the layout of a state.

Along the [`tangent`](@ref) of a scheme this is a derivative with respect to time.
"""
function rate end
