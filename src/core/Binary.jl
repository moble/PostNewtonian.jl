# A `Binary`, composed of a `BinaryState` and a `BinaryParameters`.  A `Binary` is just
# meant to encapsulate a set of numbers, their names, and the basic rules about whether they
# evolve (putting them in `BinaryState`) or not (putting them in `BinaryParameters`).  It is
# *not* meant to encode how those numbers are interpreted physically; those are features of
# the `Scheme`.
#
# A state is what evolves: a static vector of numbers, each in a field named after a
# quantity of the vocabulary.  The parameters are what does not evolve, such as the two
# bodies.  A state by itself stands for a binary of which nothing else is known, whose
# parameters are `NoParameters`.  No order is stored in a binary.
