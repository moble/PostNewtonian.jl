# `@pn_reference`, `iscompatible`, and `check_reference`.

"""
    @pn_reference module Name
        ⋮
    end

Make a reference module: the module of one paper, named by its BibTeX key, in which each
formula is typed as the paper prints it.  The vocabulary, the package's own expressions, and
the rates of a scheme are written in modules of the same kind.

The module is a [`baremodule`](@extref Julia :jl:keyword:`baremodule`), with some very basic
imports.  For example, multiplication and division are redefined to use exact arithmetic, so
that `35 / 12` is a rational and `4π` stays exact until it operates on a number from the
binary.  But this also means that the module will not define most standard functions, like
`sin` and `cos`.  If you need those, you can import them — or submit a pull request adding
them to the default imports for this macro.  A decimal literal anywhere in the module is an
error unless [`@decimals`](@ref) allows it, and so is a test item, which would never run
there; the tests of a paper stand below the `end` of its module.

# The domain

Every reference module defines `iscompatible(binary, approximation)`, which says where its
formulas can be correctly applied.

  - It is a conjunction of the restrictions on the binary, such as [`isnoneccentric`](@ref)
    and [`isspinaligned`](@ref), and of the conventions on which the formulas depend, as in
    `coordinates(approximation) isa Harmonic`.
  - It depends only on the types of the binary and of the approximation, and never on the
    values that the binary stores.  A condition on values, such as a limit on the
    inclination of a spin, is stated in the documentation of the module's domain and is not
    checked.
  - Every formula of the module checks it first, and raises [`IncompatibleBinary`](@ref)
    outside it.  The check is settled when the code is compiled, so it should compile away.
  - A module that does not define it produces an error when the module is loaded.
  - If different parts of the same paper apply to different domains, each part can be
    created as a sub-submodule, defining its own `iscompatible` or importing that of the
    submodule.
"""
macro pn_reference end

"""
    check_reference(reference, samples...)

A list of the ways in which the reference module `reference` fails its contract, which is
empty for a module that keeps it.

The test item that follows a module calls this with sample binaries, some inside the domain
of the module and some outside.  Three things are checked: every formula of the module
evaluates on a sample inside the domain; a sample outside the domain raises
[`IncompatibleBinary`](@ref); and the values agree across number types, one of which cannot
be combined with a floating-point number, so a formula that passes has rounded nothing.
"""
function check_reference end
