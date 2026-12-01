# The quantities, and the one rule that gives a quantity its value.
#
# `PNFunction` is the abstract type of every quantity, and a subtype of `Function`.  Its two
# kinds are `Variable`, whose value follows from the binary alone, and `PNExpression`, whose
# value depends on an approximation as well.  `PNExpansionVariable` is the type of a
# variable that stands for a power of `1/c`, and a family, such as `h[ℓ, m]`, is a quantity
# whose indices are parameters of its type.  A quantity is called on a binary or on a bare
# state, and a tuple, a named tuple, or an array of quantities is called as one, giving the
# value of each.
#
# The rule: a value that the binary stores comes first, then a replacement that the
# approximation gives, then the formula for this kind of binary, then the general formula,
# and otherwise `MissingVariable`.
