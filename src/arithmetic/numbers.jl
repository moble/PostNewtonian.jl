# The number type of a computation, and a number without its derivatives.

"""
    numbertype(x)
    numbertype(T)

The real number type in which a computation with `x`, or with a value of type `T`, is
carried out.

It is `Float64` for a `Float64`, for a `Complex{Float64}`, for a `QuatVec{Float64}`, for a
`Rotor{Float64}`, and for an array of any of these.  A dual number and a symbolic number are
their own number types.  This is the type in which an exact number of a formula, such as `35
/ 12` or `4π`, is evaluated when it is combined with `x`.

A method for a type covers its values as well.  Any other number type that is not a subtype
of `Real`, and a container that is not an `AbstractArray`, need a method of their own, as in
`numbertype(::Type{<:MyVector{T}}) where {T} = numbertype(T)`.
"""
numbertype(x) = numbertype(typeof(x))
numbertype(::Type{T}) where {T<:Real} = T
numbertype(::Type{Complex{T}}) where {T} = numbertype(T)
numbertype(::Type{<:AbstractArray{T}}) where {T} = numbertype(T)
numbertype(::Type{<:AbstractQuaternion{T}}) where {T} = numbertype(T)
function numbertype(::Type{T}) where {T}
    return throw(
        ArgumentError(
            "\nThe number type of a value of this type is not known.  A\n" *
            "type that is not a subtype of `Real`, `Complex`,\n" *
            "`AbstractArray`, or Quaternionic's `AbstractQuaternion`\n" *
            "needs a method of `numbertype` of its own.\n" *
            "Got `$T`.\n" *
            "See the docstring of `numbertype`.",
        ),
    )
end

"""
    primal(x)

The number `x` without its derivatives.

A number that has no derivatives is returned as it is.  A kind of number that stores
derivatives, such as a dual number, needs a method that returns its value alone.  Whatever
tests the value of a number, such as a check that a mass is positive, applies this function
first, so that the test is written once for every number type.
"""
primal(x::Union{AbstractFloat,Integer,Rational}) = x
primal(x::ForwardDiff.Dual) = primal(ForwardDiff.value(x))
