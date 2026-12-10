# The shared vocabulary — symbols in common use in the literature.
#
# The vocabulary is the package's choice of the definitions that reflect common usage,
# including those that one paper introduced and many use, such as `χₚ` and `Λ̃`, which
# observations of gravitational waves measure or bound; each cites its source.  A symbol
# that only one paper uses, or that papers define differently, stays in the module of each
# paper.  A definition here holds wherever its ingredients exist, so no state type is named
# in this module.  A shared symbol whose value comes from a series, such as `γₚₙ`, is
# declared here with no formula, so that a paper's module can name it, and is given its
# formula in `pn_expressions/`.
#
# A formula stands below the definitions of the quantities that it names, so the files are
# included in this order: the spins come after the orbit, whose frame their components need.
module PNVariables

include("physical_constants.jl")
include("masses.jl")
include("orbit.jl")
include("spins.jl")
include("finite_size.jl")

end

# The fields of a state store the quantities of this module, unless a method for its type
# names another.
vocabulary(::Type{<:BinaryState}) = PNVariables
