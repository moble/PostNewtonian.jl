# Using FastDifferentiation to generate code for values and derivatives.
#
# The code that FastDifferentiation generates for a scheme's tangent, which makes an
# evolution several times faster, and the one adapter that turns what FastDifferentiation
# returns into compiled code.
#
# The written formulas remain the reference, against which the generated code is tested, and
# an argument of the evolution bypasses this code.
