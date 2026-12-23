# The defaults of an evolution: the solver, `Vern9(lazy=false)`, the tolerances, and the
# thresholds at which an evolution stops, such as the smallest step that it accepts.

# The dimension of the field `i` of the state type `S`, which is that of the quantity of the
# vocabulary that the field stores.
function dimension(S::Type{<:BinaryState}, i::Integer)
    name = fieldname(S, i)
    q = stored_quantities(S)[i]
    applicable(dimension, q) || throw(
        ArgumentError(
            "\nThe absolute tolerance of a stored number is made from the\n" *
            "dimension of its quantity, but the quantity of this field\n" *
            "does not declare one.  A quantity that a state stores\n" *
            "needs a method of `dimension`.\n" *
            "Field: `$name`\n" *
            "State: `$S`\n" *
            "See the docstring of `dimension`.",
        ),
    )
    return dimension(q)
end

# The keywords of the solver, unless the caller gives others.  With `force_dtmin`, the
# callback of `dtmin` ends an evolution whose steps become too small, and not the solver.
function solver_defaults(binary::Binary{S}) where {S}
    T = numbertype(binary)
    # As in earlier versions of this package: about 11 digits of local accuracy in
    # `Float64`, and the same fraction of the digits of any other number type.
    ϵ = eps(T)^(11 // 16)
    mass = M(binary)
    abstol = StaticArrays.similar_type(S, T)(
        ntuple(i -> ϵ * mass^mass_dimension(dimension(S, i)), Val(fieldcount(S)))
    )
    return (
        alg=Vern9(; lazy=false),
        reltol=ϵ,
        abstol,
        dt=2T(π) / (100 * Ω(binary)),
        dtmin=sqrt(eps(T)) * mass,
        force_dtmin=true,
    )
end

# The latest frequency of an evolution, unless the caller gives another: the frequency at
# `v = 1`, with the other stored values of the binary.
default_Ωₗ(binary) = Ω(with(binary; v=1))

# The span of time, to four times the Newtonian estimate of the time to merger as in
# earlier versions of this package, ends an evolution in which `v̇` falls toward zero
# without changing sign.
function default_tspan(binary)
    merger = newtonian_merger(binary)
    return (zero(merger), 4merger)
end

# The span of time of an evolution backward to the earliest frequency `Ωₑ`: minus four times
# the Newtonian estimate at `Ωₑ`, where `v` is found from `Ω ∝ v³`, in the number type of
# the binary.  The estimate at the binary is not subtracted, because the difference is too
# small for a short leg that starts late, where `v̇` may be far below its Newtonian value.
function default_tspan(binary, Ωₑ)
    ratio = convert(numbertype(binary), cbrt(Ωₑ / Ω(binary)))
    merger = newtonian_merger(with(binary; v=v(binary) * ratio))
    return (zero(merger), -4merger)
end

# The Newtonian estimate of the time to merger, as in earlier versions of this package.
newtonian_merger(binary) = 5 * M(binary) / (256 * ν(binary) * v(binary)^8)
