# `check_reference`, the contract of a formula module, and the number type that it needs.

"""
    Strict(x)
    Strict(value::BigFloat, Val(:exact))

A number that refuses to be combined with a floating-point number, so that a formula
evaluated in it is known not to have rounded any number.

A `Strict` stores a `BigFloat`, and each of its operations performs the same operation of
`BigFloat`, so its values equal, exactly, those of a formula evaluated in `BigFloat`.  It is
made from, and combined with, an integer, a rational, or an irrational constant such as `π`.
A float of any kind, `BigFloat` included, can't be combined with it, so an expression that
combines the two raises an error.  The second form stores a `BigFloat` that the caller
knows to be exact, such as a number of a binary that is being checked.  A function without
a method for `Strict` raises an error, and methods are added as formulas need them.
"""
struct Strict <: Real
    value::BigFloat
    Strict(value::BigFloat, ::Val{:exact}) = new(value)
end

# The numbers that a `Strict` combines with, because their values are exact.
const Exactly = Union{Integer,Rational,AbstractIrrational}

Strict(x::Exactly) = Strict(BigFloat(x), Val(:exact))

# Base's rule for an irrational and another `Real` goes through `Float64`, so the rule with
# the irrational first is needed as well.
Base.promote_rule(::Type{Strict}, ::Type{<:Exactly}) = Strict
Base.promote_rule(::Type{<:AbstractIrrational}, ::Type{Strict}) = Strict

# A `Strict` is already as precise as it can be; Quaternionic's `exp` calls `float`.
Base.float(x::Strict) = x
Base.float(::Type{Strict}) = Strict

for operation ∈ (:+, :-, :*, :/, :^)
    @eval function Base.$operation(a::Strict, b::Strict)
        return Strict($operation(a.value, b.value), Val(:exact))
    end
end
Base.:^(a::Strict, n::Integer) = Strict(a.value^n, Val(:exact))
# Base raises a complex float to a whole power by squaring, and a `Complex{Strict}` would
# otherwise reach `z^Complex(n)`.
function Base.:^(z::Complex{Strict}, n::Integer)
    n ≥ 0 && return Base.power_by_squaring(z, n)
    return Base.power_by_squaring(inv(z), -n)
end
# Without this, the method above and Base's for a `Bool` would be ambiguous.
Base.:^(z::Complex{Strict}, n::Bool) = n ? z : one(z)
# A literal power, such as `a^-2`, is computed as `BigFloat` computes it.
function Base.literal_pow(::typeof(^), a::Strict, power::Val)
    return Strict(Base.literal_pow(^, a.value, power), Val(:exact))
end
for f ∈ (:-, :sqrt, :cbrt, :log, :exp, :sin, :cos, :abs)
    @eval Base.$f(a::Strict) = Strict($f(a.value), Val(:exact))
end
for comparison ∈ (:(==), :<, :<=, :isless)
    @eval Base.$comparison(a::Strict, b::Strict) = $comparison(a.value, b.value)
end
Base.isfinite(a::Strict) = isfinite(a.value)

Base.show(io::IO, a::Strict) = print(io, "Strict(", a.value, ")")
