# Functions that make one binary from another, even if it involves projection and may be
# lossy.
#
# `aligned` keeps only the components of the spins along `ℓ̂`, and `swapped` exchanges the
# labels of the two bodies.  `with` changes some stored values, and `solved` finds the
# binary in which a quantity that is not stored has a given value, by varying one stored
# variable.  The constructor of each state type from any binary that supplies the variables
# it stores is defined here once, for every state type.
