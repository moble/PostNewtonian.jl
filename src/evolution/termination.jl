# Conditions that end an evolution, implemented as callbacks for the solver.

# The callbacks that end the evolution of `binary` under `scheme`, and the record in which
# they write the name of the first condition that ends it.  They do not save anything,
# because the solver saves the last step.
function evolution_callbacks(binary, scheme, Ωₗ, dtmin)
    f = RightHandSide(binary, scheme)
    record = Ref{Union{Nothing,Symbol}}(nothing)
    function ended!(name)
        record[] === nothing && (record[] = name)
        return name !== nothing
    end
    gap(u, _, _) = Ωₗ - Ω(relabeled(f, u), approximation(scheme))
    reached = ContinuousCallback(
        gap,
        integrator -> (ended!(:Ωₗ); terminate!(integrator));
        save_positions=(false, false),
    )
    failed = DiscreteCallback(
        (u, t, integrator) -> ended!(failed_condition(f, u, t, integrator, dtmin)),
        terminate!;
        save_positions=(false, false),
    )
    return CallbackSet(reached, failed), record
end

# The name of the first condition that fails after a step, or `nothing`.  `termination` is
# given the derivative of the dense output, which is the tangent to within the tolerances.
function failed_condition(f::RightHandSide, u, t, integrator, dtmin)
    (all(isfinite, u) && isfinite(t) && isfinite(integrator.dt)) || return :nonfinite
    abs(integrator.dt) ≤ dtmin && return :dtmin
    binary = relabeled(f, u)
    rates = relabeled(typeof(binary.state), get_du(integrator))
    return first_failed(termination(binary, rates, f.scheme))
end

# The name of the first of the named numbers `conditions` that is not positive, or
# `nothing`.  `NaN` is not positive.
function first_failed(conditions)
    index = findfirst(condition -> !(condition > 0), values(conditions))
    return index === nothing ? nothing : keys(conditions)[index]
end

# The name of the condition that ended an evolution: the one in the record, `:tspan` at the
# end of the span of time, or else that of the solver's return code, such as `:MaxIters`.
function condition_that_ended(solution, record)
    record[] === nothing || return record[]
    solution.retcode == SciMLBase.ReturnCode.Success && return :tspan
    return Symbol(solution.retcode)
end
