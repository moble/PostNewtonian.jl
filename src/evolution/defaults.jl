# The defaults of an evolution: the solver, `Vern9(lazy=false)`, the tolerances, and the
# thresholds at which an evolution stops, such as the smallest step that it accepts.

# The power of the total mass in the unit of each quantity that a state stores, with
# `G = c = 1`.  The fields of a new kind of state must be added here.
const MASS_DIMENSIONS = (M₁=1, M₂=1, χ₁ˡ=0, χ₂ˡ=0, v=0, Φ=0)

# That power for the field `i` of the state type `S`.
function mass_dimension(S, i)
    name = fieldname(S, i)
    haskey(MASS_DIMENSIONS, name) || throw(
        ArgumentError(
            "\nThe absolute tolerance of a stored number is made from the\n" *
            "power of the total mass in its unit, which is not known for\n" *
            "this field.  The fields of a new kind of state must be added\n" *
            "to `MASS_DIMENSIONS` in `src/evolution/defaults.jl`.\n" *
            "Field: `$name`\n" *
            "State: `$S`\n" *
            "See the docstring of `orbital_evolution`.",
        ),
    )
    return MASS_DIMENSIONS[name]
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
        ntuple(i -> ϵ * mass^mass_dimension(S, i), Val(fieldcount(S)))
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
# `v = 1`.  `Ω` is proportional to `v³` for given masses.
default_Ωₗ(binary) = Ω(binary) / v(binary)^3

# The span of time, to four times the Newtonian estimate of the time to merger as in
# earlier versions of this package, ends an evolution in which `v̇` falls toward zero
# without changing sign.
function default_tspan(binary)
    merger = 5 * M(binary) / (256 * ν(binary) * v(binary)^8)
    return (zero(merger), 4merger)
end
