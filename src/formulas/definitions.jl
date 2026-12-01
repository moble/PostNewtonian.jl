# `@variable`, `@pn_expression`, `@pn_expansion`, and `@decimals`, which turn a formula
# typed as its paper prints it into methods of a quantity.
#
# `@variable` and `@pn_expression` share one implementation, and `@pn_expansion` marks the
# series inside a formula.  The macros do four things to a formula and nothing else: they
# give each name of a quantity its value, by the rule of `quantity_types.jl`; they turn a
# fractional power into an integer power of a root; they evaluate the inside of
# `@pn_expansion` with the orders counted; and, in a reference module, they put the check of
# the module's domain in front of the formula.  A decimal literal in a formula is an error,
# unless `@decimals` is written in front of the definition, the series, or the number, to
# say that each decimal means exactly the decimal that is written.
