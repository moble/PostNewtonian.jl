# Conditions that end an evolution, implemented as callbacks for the solver.
#
# The evolution's own conditions are reaching the final frequency, which is the only one
# located exactly, a step that has become too small, and a number that is no longer finite.
# The callbacks are made from these and from the scheme's `termination`.
