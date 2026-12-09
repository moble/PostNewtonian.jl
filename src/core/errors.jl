# The exceptions that this package raises.

"""
    MissingVariable(quantity, binary)

The exception raised when a quantity is asked of a binary that neither stores its value nor
has a formula for it.

`quantity` is the name of the quantity, and `binary` is the type of the binary.  A state by
itself, for example, doesn't store information about the types of bodies, so a quantity that
tries to read the body raises this exception for it.
"""
struct MissingVariable <: Exception
    quantity::Symbol
    binary::Type
end

function Base.showerror(io::IO, e::MissingVariable)
    return print(
        io,
        "MissingVariable:\n",
        "A quantity is neither stored in the binary nor given by a\n",
        "formula for a binary of its type.\n",
        "Quantity: `$(e.quantity)`\n",
        "Binary: `$(e.binary)`\n",
        "See the docstring of `MissingVariable`, and \"How a formula\n",
        "is evaluated\" in the Design section of the documentation.",
    )
end

"""
    MissingApproximation(quantity)

The exception raised when a quantity that needs an approximation is called without one, on
a binary that does not store its value.

`quantity` is the name of the quantity — a PN expression, or a variable whose value is
supplied by an approximation.  We don't assume any approximation, so the caller has to
specify one, as in `ℱ(binary, approximation)`.
"""
struct MissingApproximation <: Exception
    quantity::Symbol
end

function Base.showerror(io::IO, e::MissingApproximation)
    return print(
        io,
        "MissingApproximation:\n",
        "`$(e.quantity)` needs an approximation, and we do not assume one, so\n",
        "it has to be called as `$(e.quantity)(binary, approximation)`.\n",
        "See the docstring of `PNApproximation`.",
    )
end

"""
    IncompatibleBinary(quantity, reference, binary, approximation)

The exception raised when a formula is evaluated outside the domain of its reference module.

`quantity` is the name of the quantity, `reference` is the module that holds its formula,
and `binary` and `approximation` are the types of the binary and of the approximation.  The
domain is whatever the `iscompatible` function of the module accepts, described in
[`@pn_reference`](@ref).  It may depend on either type, because the conventions of an
approximation are parameters of its type.  A formula can be used outside of its domain only
by mapping, as through [`aligned`](@ref).
"""
struct IncompatibleBinary <: Exception
    quantity::Symbol
    reference::Module
    binary::Type
    approximation::Type
end

function Base.showerror(io::IO, e::IncompatibleBinary)
    return print(
        io,
        "IncompatibleBinary:\n",
        "A formula was evaluated outside the domain of its reference\n",
        "module, which is where the function `iscompatible` of that\n",
        "module is true.\n",
        "Formula: `$(e.reference).$(e.quantity)`\n",
        "Domain: `$(e.reference).iscompatible`\n",
        "Binary: `$(e.binary)`\n",
        "Approximation: `$(e.approximation)`\n",
        "See the docstring of `IncompatibleBinary`, and \"How a\n",
        "formula is evaluated\" in the Design section of the\n",
        "documentation.",
    )
end
