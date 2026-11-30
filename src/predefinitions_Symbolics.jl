# Pre-define a few functions / structs that the Symbolics extension can extend

"""
    hold(x)

Delay evaluation of the argument in `Symbolics` expressions.

This is just a helper function that acts trivially — like the `identity` function — but also
gets registered with `Symbolics` to avoid evaluation of the argument.  For example, we can
preserve expressions like `π^2`, which Julia would normally convert directly to a `Float64`.

Note that you probably don't want to use this function directly; this will probably be done
for you by [`@pn_expression`](@ref PostNewtonian.@pn_expression) or similar.  If you *do*
want to use this directly, you probably want another layer of indirection to construct
something like `Symbolics.Num(SymbolicUtils.Term(hold, [x]))` so that you can use the result
in a symbolic expression.
"""
function hold end

"""
    unhold(expr)

Remove occurrences of [`hold`](@ref) from an `Expr`.
"""
function unhold end

"""
    SymbolicPNSystem(PNType, PNOrder=typemax(Int))

Construct a `PNSystem` of type `PNType`, such as `BBH`, whose fundamental variables are
variables from [`Symbolics.jl`](https://symbolics.juliasymbolics.org/).  This method is
defined only when `Symbolics` is loaded.

# Examples
```jldoctest
julia> using Symbolics

julia> using PostNewtonian: M₁, M₂, χ⃗₁, χ⃗₂, SymbolicPNSystem, BBH

julia> symbolic_pnsystem = SymbolicPNSystem(BBH)
14-element BBH{Num, Vector{Num}, 9223372036854775805//2}:
  M₁
  M₂
 χ⃗₁ˣ
 χ⃗₁ʸ
 χ⃗₁ᶻ
 χ⃗₂ˣ
 χ⃗₂ʸ
 χ⃗₂ᶻ
  Rʷ
  Rˣ
  Rʸ
  Rᶻ
   v
   Φ

julia> M₁(symbolic_pnsystem), M₂(symbolic_pnsystem)
(M₁, M₂)

julia> χ⃗₁(symbolic_pnsystem)
 + χ⃗₁ˣ𝐢 + χ⃗₁ʸ𝐣 + χ⃗₁ᶻ𝐤

julia> χ⃗₂(symbolic_pnsystem)
 + χ⃗₂ˣ𝐢 + χ⃗₂ʸ𝐣 + χ⃗₂ᶻ𝐤
```
"""
struct SymbolicPNSystem{NT,ST,PNOrder} <: PNSystem{NT,ST,PNOrder}
    state::ST
    Λ₁::NT
    Λ₂::NT
end
