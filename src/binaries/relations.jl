# Functions that make one binary from another, even if it involves projection and may be
# lossy.

# A state of any type, made from the values of its stored quantities on any binary, as in
# `Quasispherical(binary)` for a quasicircular `binary`.
function (::Type{S})(binary::Binary) where {S<:BinaryState}
    quantities = stored_quantities(S)
    if any(isnothing, quantities)
        field = fieldname(S, findfirst(isnothing, quantities))
        throw(
            ArgumentError(
                "\nA state is made from a binary by evaluating the quantity\n" *
                "that each field stores, but this field does not store a\n" *
                "quantity of the state's vocabulary.\n" *
                "Field: `$field`\n" *
                "State: `$S`\n" *
                "See the docstring of `BinaryState`.",
            ),
        )
    end
    return S(map(q -> q(binary), quantities)...)
end

"""
    aligned(binary)

The binary with only the components of the spins along `ℓ̂`.

This is the mapping by which a formula for aligned spins is applied to a binary whose spins
precess — for example, as `ℱ(aligned(binary))` inside another formula.  The result has a
frame of its own, with `ℓ̂` along `ẑ`, so it is for formulas whose values do not depend on
the frame: scalars, and modes in the co-orbital frame.

The method depends on the trait of the orbit.  A binary on a noneccentric orbit becomes a
[`Quasicircular`](@ref) binary with the same parameters, masses, `v`, and `Φ`, and with the
components [`χ₁ˡ`](@ref) and [`χ₂ˡ`](@ref) of its spins along `ℓ̂`.  The frame of the result
is turned about `ẑ` by `Φ`.  The projection of an eccentric binary is not written yet, so it
raises a `MethodError` rather than dropping the eccentricity.
"""
function aligned end
aligned(binary::Binary) = aligned(binary, orbit_trait(binary))

"""
    swapped(binary)

Return the same binary with the labels of the two bodies exchanged.

For example, the vector `n̂` points from one body to the other, so it is reversed.  This is
useful for defining a quantity on body 2 from the same formula on body 1, wherever we don't
want to re-implement it explicitly.

The masses, the spins, and the bodies are exchanged, and the frame is turned by π about
`ℓ̂`, so `n̂` and `λ̂` are reversed and `ℓ̂` is kept: the rotor `R` becomes `R 𝐤`, and the
phase `Φ` becomes `Φ + π`.  Each state type gives its own method, since only a state's file
refers to its fields.  Swapping twice gives the same binary physically, but with the phase
`Φ + 2π` and the rotor `-R`, so the result is not `==` to the original.
"""
function swapped end
swapped(binary::Binary) = Binary(swapped(binary.state), swapped(binary.parameters))
swapped(parameters::NoParameters) = parameters

"""
    with(binary; values...)
    with(approximation; parts...)

A copy of a binary with some of its stored values changed, as in `with(binary; v=0.3)`, or a
copy of an approximation with some of its parts changed, as in `with(approximation;
coordinates=ADM())`.

For a binary, each name may be given in Unicode or ASCII, as in `with(binary; Φ=0)` or
`with(binary; Phi=0)`.  Only a value that the state stores can be changed, so the spins of a
quasispherical state, which stores their components, are changed as in `with(binary;
χ₁ˣ=0.1)`.  The number type of the result is the promotion of the binary's and of the new
values', so `with(binary; v=big(3)/10)` is a binary of `BigFloat`.  The parameters are kept,
and [`map_numbers`](@ref) converts each of their numbers to the promotion of that type and
its own.  A star of `BigFloat` beside a state of `Float64` therefore keeps its digits.

For a [`PNApproximation`](@ref), the parts are those of its constructor: `orders`,
`coordinates`, `spin_variables`, `incomplete`, and `replacements`.  A part that is given
takes the place of the old one whole, so a replacement is added as in `with(approximation;
replacements=(replacements(approximation)..., r => 10))`.  A quantity that the approximation
already replaces can't be replaced again in this way, because an approximation refuses a
quantity that is replaced twice.
"""
function with end

function with(binary::Binary; changes...)
    state = binary.state
    S = typeof(state)
    names = map(unicode_name, keys(changes))
    allunique(names) || throw(
        ArgumentError(
            "\nA stored value was given twice, once in each spelling.\n" *
            "Got `$(join(keys(changes), ", "))`.\n" *
            "See the docstring of `with`.",
        ),
    )
    given = NamedTuple{names}(values(values(changes)))
    for name ∈ names
        hasfield(S, name) || throw(
            ArgumentError(
                "\nOnly a value that the state stores can be changed, and this\n" *
                "one is not stored.\n" *
                "Got `$name`.\n" *
                "Fields: `$(join(fieldnames(S), ", "))`\n" *
                "See the docstring of `with`.",
            ),
        )
    end
    T = promote_type(numbertype(state), map(numbertype, values(given))...)
    fields = map(
        name -> haskey(given, name) ? given[name] : getfield(state, name), fieldnames(S)
    )
    # A number of the parameters may have a wider type than `T`, which it keeps.
    promoted(x) = convert(promote_type(T, typeof(x)), x)
    parameters = map_numbers(promoted, binary.parameters)
    return Binary(StaticArrays.similar_type(S, T)(fields...), parameters)
end

function with(approximation::PNApproximation; parts...)
    known = (:orders, :coordinates, :spin_variables, :incomplete, :replacements)
    for name ∈ keys(parts)
        name ∈ known || throw(
            ArgumentError(
                "\nThe parts of a `PNApproximation` that can be changed are\n" *
                "`orders`, `coordinates`, `spin_variables`, `incomplete`,\n" *
                "and `replacements`.\n" *
                "Got `$name`.\n" *
                "See the docstring of `with`.",
            ),
        )
    end
    return PNApproximation(
        get(parts, :orders, orders(approximation)),
        get(parts, :coordinates, coordinates(approximation)),
        get(parts, :spin_variables, spin_variables(approximation)),
        get(parts, :incomplete, incomplete(approximation)),
        get(parts, :replacements, replacements(approximation)),
    )
end

"""
    solved(binary, q => value, approximation; varying)

The binary in which the PN expression `q`, which is not stored, has the given value, reached
by varying the one stored variable `varying`.

This inverts a formula, as in `solved(binary, ℰ => -0.01, approximation; varying=v)`.  The
root is found by Newton's method from the binary, with the slope `Derivative(q, varying)`.
After a step smaller than a few times the precision of `varying`, or at a binary where `q`
equals the value to within a few roundings, one more step is taken, so that the
derivatives that dual numbers in the binary or in `value` hold are those of the root.  It
raises an error if the iteration does not converge within 50 steps, and when the state
does not store `varying`.  A target that is a variable, such as `Ω`, does not have a
method, because the derivative of a variable is not written yet.

The root is the one that Newton's method reaches, which need not be the nearest: `ℰ` has a
minimum in `v`, so a start far below the root may cross it.  A root that is not a binary,
because a mass is not positive, the magnitude of a spin is above 1, or `v` is not between 0
and 1, raises an `ArgumentError`, which names the value that is outside: `v`, or an entry of
[`validity`](@ref).  These are quantities of the package's vocabulary, so the root isn't
tested if the state declares another [`vocabulary`](@ref).
"""
function solved end

function solved(
    binary::Binary,
    target::Pair{<:PNExpression},
    approximation::Approximation;
    varying::Variable,
)
    S = typeof(binary.state)
    isstored(varying, S) || throw(
        ArgumentError(
            "\nA formula is solved by varying a variable that the state\n" *
            "of the binary stores, and this state does not store it.\n" *
            "Variable: `$varying`\n" *
            "State: `$S`\n" *
            "See the docstring of `solved`.",
        ),
    )
    expression, goal = target
    slope = Derivative(expression, varying)
    name = nameof(varying)
    function newton(binary)
        residual = expression(binary, approximation) - goal
        x = varying(binary) - residual / slope(binary, approximation)
        return with(binary; NamedTuple{(name,)}((x,))...), residual
    end
    for _ ∈ 1:50
        stepped, residual = newton(binary)
        done = converged(varying(stepped), varying(binary))
        binary = stepped
        if done || abs(primal(residual)) ≤ 4eps(oftype(primal(residual), abs(primal(goal))))
            root = first(newton(binary))
            outside = outside_domain(root)
            outside === nothing || throw(
                ArgumentError(
                    "\nNewton's method found where the quantity has the given\n" *
                    "value, but there one of the values of the binary lies\n" *
                    "outside its domain.  A start nearer the intended root may\n" *
                    "find that root instead.\n" *
                    "Got `$(first(outside)) = $(last(outside))`.\n" *
                    "Variable: `$varying`\n" *
                    "See the docstring of `solved`.",
                ),
            )
            return root
        end
    end
    return throw(
        ArgumentError(
            "\nNewton's method did not find where the quantity has the\n" *
            "given value within 50 steps.\n" *
            "Quantity: `$expression`\n" *
            "Got `$goal`.\n" *
            "See the docstring of `solved`.",
        ),
    )
end

# The name and the value of the first number that no binary has, among the entries of
# `validity` and `v`, or `nothing`.  The magnitude of a spin may be 1, to within rounding,
# as that of an extremal black hole is.  A state with another vocabulary isn't tested.
function outside_domain(binary)
    vocabulary(binary) === PNVariables || return nothing
    for (name, value) ∈ pairs(map(primal, validity(binary)))
        lowest = name ∈ (:χ₁deficit, :χ₂deficit) ? -8eps(typeof(value)) : 0
        value > lowest || return name => value
    end
    frequency_parameter = primal(v(binary))
    return 0 < frequency_parameter < 1 ? nothing : :v => frequency_parameter
end

"""
    fixed_point(f, start)

The fixed point of the function `f`, the number `y` for which `f(y) == y`, found by applying
`f` repeatedly from `start`.

This is for a map that contracts strongly, such as a PN parameter that appears in its own
series only at a high order.  As in [`solved`](@ref), after a step smaller than a few times
the precision of the value, one more step is taken, so that the derivatives that dual
numbers hold are those of the fixed point.  The iteration may take two steps for each bit of
the precision, and at least 100.  If it does not converge within them, it raises a
`DomainError`, because the numbers from which `f` is made then lie outside the domain in
which the fixed point can be found, as a large `v` does for the separation [`r`](@ref).
"""
function fixed_point(f::F, start) where {F}
    value = start
    limit = max(100, 2precision(typeof(primal(start))))
    for _ ∈ 1:limit
        next = f(value)
        done = converged(next, value)
        value = next
        done && return f(value)
    end
    return throw(
        DomainError(
            value,
            "The iteration did not reach a fixed point in $limit steps,\n" *
            "and this is the value after the last step.\n" *
            "See the docstring of `fixed_point`.",
        ),
    )
end

# Whether an iteration that stepped from `previous` to `next` has converged: whether the
# step is smaller than a few times the precision of `next`.
function converged(next, previous)
    return abs(primal(next - previous)) ≤ 4eps(abs(primal(next)))
end
