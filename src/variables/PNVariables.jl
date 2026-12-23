# The shared vocabulary — symbols in common use in the literature.

"""
    PNVariables

The formula module of the shared vocabulary: the symbols that many papers use, such as the
masses, the spins, and the orbital variables.

The vocabulary is the package's choice of the definitions that reflect common usage,
including some that one paper introduced and many others use, and the source of each is
cited.  A symbol that only one paper uses, or that papers define differently, stays in the
module of each paper.  A definition here holds wherever its ingredients exist, so state
types are not named anywhere in this module, and its domain is every binary.  A shared
symbol whose value comes from a series, such as `γₚₙ`, is declared here without a formula,
so that a paper's module can name it.

Every field of a `BinaryState` should be a quantity of this module, unless another module is
declared for the state type with [`vocabulary`](@ref).  Every quantity of this module is
public in `PostNewtonian`, in both of its spellings, so a paper's module imports one as in
`import PostNewtonian: M as m`.  There are two exceptions.  The notation that several papers
share and the package itself does not use, such as the components of the spins along `n̂`
and `ℓ̂`, is imported from this module, as in `import PostNewtonian.PNVariables: Sˡ as Sₗ`.
The components that a state stores in place of a vector or a rotor, such as `χ₁ˣ` and
`Rʷ`, are not public either.
"""
@formulas module PNVariables

iscompatible(binary, approximation) = true

# The dimensions that the quantities declare.
import PostNewtonian: 𝐌, 𝐋, 𝐓, 𝐀, Dimensionless

# A formula stands below the quantities that it names, so the spins come after the orbit,
# whose frame is needed to define the components.
include("physical_constants.jl")
include("masses.jl")
include("orbit.jl")
include("spins.jl")
include("shared_notation.jl")
include("finite_size.jl")

end

# The fields of a state store the quantities of this module, unless a method for its type
# names another.
vocabulary(::Type{<:BinaryState}) = PNVariables
