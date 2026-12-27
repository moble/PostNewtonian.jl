# `c` and `G`.

"""
    c

The speed of light, which is 1 in the units of the package.

It will be used wherever a paper prints it, so that a formula can be compared more directly
with the paper's.  The orders of a series are counted by powers of `1/c`, and `c` is the
[`PNExpansionVariable`](@ref) with power −1, so inside [`@pn_expansion`](@ref) a term
proportional to `1/c^2` is counted at relative one-PN order, for example.  Everywhere else,
`c` is the number 1.  The name is its own ASCII spelling.
"""
@variable c::PNExpansionVariable{-1} = 1
dimension(::typeof(c)) = 𝐋 / 𝐓

"""
    G

Newton's gravitational constant, which is 1 in the units of the package.

It will be used wherever a paper prints it, so that a formula can be compared more directly
with the paper's.  It does not count toward any order.  (This package does not currently
implement post-Minkowskian expansions analogous to the post-Newtonian expansions.)  The name
is its own ASCII spelling.
"""
@variable G = 1
dimension(::typeof(G)) = 𝐋^3 / (𝐌 * 𝐓^2)
