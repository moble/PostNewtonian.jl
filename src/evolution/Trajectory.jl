# `Trajectory`: a vector of binaries with their times, the scheme, and the approximation.
#
# It has two kinds of storage: `Solved`, which wraps the solver's output for each direction
# and evaluates at any time by the solver's dense output, and `Sampled`, a set of steps with
# one vector of times and one of states.  Square brackets select stored steps, and
# parentheses evaluate at times.  A quantity called on a trajectory gives its value at each
# step, and `ODESolution(trajectory)` returns the solver's own output.
