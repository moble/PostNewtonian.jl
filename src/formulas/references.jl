# `@pn_reference`, `iscompatible`, and `check_reference`.
#
# `@pn_reference module Name … end` makes a reference module: the module of a paper, or of
# formulas that the package writes in the same language, such as the rates of the TaylorT
# schemes.  It is a `baremodule` that imports the arithmetic of
# `PNBase`, the definition macros, the irrational constants, and the predicates, and in
# which a decimal literal anywhere and a test item are errors.  Each such module defines
# `iscompatible`, which states the binaries to which its formulas apply.  `check_reference`
# is the contract that a paper's test item calls; the test item follows the module in the
# paper's file, outside it, and `check_reference` returns a list of problems, so that the
# source does not depend on `Test`.
