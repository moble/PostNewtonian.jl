# `Approximation`, which encapsulates every choice that the physics does not fix, and its
# subtype `PNApproximation`.
#
# A `PNApproximation` has one PN order, stored as a rational in a type parameter; a rule for
# orders at which an expression is only partly known, `KeepIncomplete` or
# `TruncateIncomplete`; and replacements, each of which gives a PN expression a value in
# place of its formula.  The constructor that a user calls is in
# `pn_expressions/choices.jl`, beside the package's defaults for the symbols that papers
# leave open.
