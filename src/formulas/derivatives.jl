# `Derivative` and `rate`, the two derivatives of a quantity, which share one mechanism.
#
# `Derivative(q, v)` is the partial derivative of `q` with respect to a variable that the
# state stores, the other stored numbers held fixed, and it is itself a quantity, with a
# value and a series.  `rate(q, binary, approximation, direction)` is the derivative of `q`
# along a direction in the space of states.  Each is one evaluation of `q` on dual numbers,
# and this is the only file that makes dual numbers.
