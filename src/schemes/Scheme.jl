# `Scheme`, a way of turning the formulas into the rate of change of a binary, and
# `check_scheme`, the contract of a scheme.
#
# A scheme holds an approximation and supplies three functions: `approximation(scheme)`;
# `tangent(binary, scheme)`, the rate of change of each number that the state stores, in the
# layout of the state; and `termination(binary, tangent, scheme)`, named numbers, each of
# which is positive while the evolution may continue.  Nothing here refers to the solver.
