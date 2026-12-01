# The arithmetic of a formula, which keeps exact numbers exact.
#
# `PNBase` is the module whose operations a reference module uses in place of those of
# `Base`.  Integers and rationals combine exactly, with overflow checked.  An irrational
# constant, or an exact number such as `4π`, `ln(2)`, or `√(15 / 14)`, stays a recipe until
# it meets an inexact number, such as a floating-point or a dual number, and is then
# evaluated in that number's type.  A rational is converted as `T(num) / T(den)`, so that
# the compiler can fold it.
