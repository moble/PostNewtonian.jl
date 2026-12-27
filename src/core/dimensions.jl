# The dimensions of physical quantities, in mass, length, time, and angle.

"""
    Dimension(mass, length, time, angle)

The dimension of a physical quantity, as the integer exponents of mass, length, time, and
angle.

A dimension is written as a product of powers of [`𝐌`](@ref), [`𝐋`](@ref), [`𝐓`](@ref), and
[`𝐀`](@ref), as in `𝐌 * 𝐋^2 / 𝐓^2` for an energy, and it is printed in the same way.  The
dimension of a pure number is [`Dimensionless`](@ref).  Dimensions are multiplied, divided,
and raised to integer powers, and two of them are equal when their four exponents are.
Angle is a dimension of its own, following [MohrEtAl2022](@citet), so that an angular
frequency is `𝐀 / 𝐓`.
"""
struct Dimension
    mass::Int
    length::Int
    time::Int
    angle::Int
end

"""
    𝐌

The dimension of mass.  See [`Dimension`](@ref).
"""
const 𝐌 = Dimension(1, 0, 0, 0)

"""
    𝐋

The dimension of length.  See [`Dimension`](@ref).
"""
const 𝐋 = Dimension(0, 1, 0, 0)

"""
    𝐓

The dimension of time.  See [`Dimension`](@ref).
"""
const 𝐓 = Dimension(0, 0, 1, 0)

"""
    𝐀

The dimension of angle, as [MohrEtAl2022](@citet) write it.  See [`Dimension`](@ref).
"""
const 𝐀 = Dimension(0, 0, 0, 1)

"""
    Dimensionless

The dimension of a pure number, with every exponent zero.  See [`Dimension`](@ref).
"""
const Dimensionless = Dimension(0, 0, 0, 0)

"""
    exponents(d)

The exponents of mass, length, time, and angle in the [`Dimension`](@ref) `d`, as a tuple
of four integers, such as `(1, 2, -2, 0)` for `𝐌 * 𝐋^2 / 𝐓^2`.
"""
exponents(d::Dimension) = (d.mass, d.length, d.time, d.angle)

Base.:*(a::Dimension, b::Dimension) = Dimension((exponents(a) .+ exponents(b))...)
Base.inv(a::Dimension) = Dimension((.-exponents(a))...)
Base.:/(a::Dimension, b::Dimension) = a * inv(b)
Base.:^(a::Dimension, n::Integer) = Dimension((n .* exponents(a))...)

# Printed as the code that makes it: positive powers over negative ones, or the negative
# powers alone, as in `𝐓^-1`.
function Base.show(io::IO, d::Dimension)
    d == Dimensionless && return print(io, "Dimensionless")
    power(symbol, k) = k == 1 ? symbol : "$symbol^$k"
    named = zip(("𝐌", "𝐋", "𝐓", "𝐀"), exponents(d))
    above = [power(symbol, k) for (symbol, k) ∈ named if k > 0]
    below = [power(symbol, -k) for (symbol, k) ∈ named if k < 0]
    if isempty(above)
        return print(io, join((power(symbol, k) for (symbol, k) ∈ named if k < 0), " * "))
    end
    print(io, join(above, " * "))
    isempty(below) && return nothing
    print(io, " / ", length(below) == 1 ? only(below) : "(" * join(below, " * ") * ")")
    return nothing
end

"""
    mass_dimension(d)

The power of the unit of mass in the unit of a quantity of the dimension `d`, with `G = c =
1`, which is the sum of the exponents of mass, length, and time in `d`.

We assume that length and a time are both measured in the unit of mass, multiplied by
appropriate factors of `G` and `c`.  An angle does not change when the unit of mass does, so
its exponent is not counted.  For example, `mass_dimension(𝐀 / 𝐓) == -1`, and the
dimensions of `G` and `c` have the power 0.  The absolute tolerance of an evolution is made
from the appropriate power of mass for each number stored in the state, so that the
evolution does not depend on the unit of mass.
"""
mass_dimension(d::Dimension) = d.mass + d.length + d.time
