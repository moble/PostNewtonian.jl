# The exceptions that this package raises.
#
# `MissingVariable` is raised for a quantity that a binary neither stores nor can compute,
# `MissingApproximation` for a PN expression called without an approximation, and
# `IncompatibleBinary` for a formula called on a binary outside the domain of its module.
# Each message names the quantity and the kind of binary.
