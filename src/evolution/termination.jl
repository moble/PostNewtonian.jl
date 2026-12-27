# Conditions that end an evolution, implemented as callbacks for the solver.

# The callbacks that end the evolution of `binary` under `scheme`, and the record in which
# they record the first condition that ends it.  The frequency at which the evolution ends
# is given with its name, as `:Ωₗ => Ωₗ`.  They do not save anything, because the solver
# saves the last step.  The step in which the frequency is reached has been cut short there,
# so its conditions are not checked, and it is never taken back.
function evolution_callbacks(binary, scheme, (name, target), dtmin)
    f = RightHandSide(binary, scheme)
    record = Ref{Union{Nothing,Symbol}}(nothing)
    function ended!(name)
        record[] === nothing && (record[] = name)
        return name !== nothing
    end
    gap(u, _, _) = target - Ω(relabeled(f, u), approximation(scheme))
    reached = ContinuousCallback(
        gap,
        integrator -> (ended!(name); terminate!(integrator));
        save_positions=(false, false),
    )
    failed = DiscreteCallback(
        (u, t, integrator) ->
            record[] === nothing && ended!(failed_condition(f, u, t, integrator, dtmin)),
        terminate!;
        save_positions=(false, false),
    )
    return CallbackSet(reached, failed), record
end

# The name of the first condition that fails after a step, or `nothing`.  `termination` is
# given the derivative of the dense output, which is the tangent to within the tolerances.
# The solver accepts a step of the smallest length, which is `dtmin` or the spacing of the
# times, whatever its error, and saves a step only after this function returns.  So a step
# is taken back here if its numbers can't be trusted: if one is not finite, if the step has
# the smallest length, or if its dense output is `NaN`.
function failed_condition(f::RightHandSide, u, t, integrator, dtmin)
    if !(all(isfinite, u) && isfinite(t) && isfinite(integrator.dt))
        take_back!(integrator)
        return :nonfinite
    end
    if abs(integrator.dt) ≤ max(dtmin, eps(t))
        take_back!(integrator)
        return :dtmin
    end
    binary = relabeled(f, u)
    rates = relabeled(typeof(binary.state), get_du(integrator))
    conditions = termination(binary, rates, f.scheme)
    failed = first_failed(conditions)
    # The dense output is `NaN` if one of its stages lay where a formula isn't defined, and
    # that is then the reason that the evolution ends, not the first condition to be `NaN`.
    if failed !== nothing && isnan(conditions[failed])
        take_back!(integrator)
        return :nonfinite
    end
    return failed
end

# Put the integrator back where its last step began.
function take_back!(integrator)
    integrator.u, integrator.t = integrator.uprev, integrator.tprev
    return nothing
end

# The symbol of the first of the named numbers `conditions` that is not positive, or
# `nothing`.  `NaN` is not positive.
function first_failed(conditions)
    index = findfirst(condition -> !(condition > 0), values(conditions))
    return index === nothing ? nothing : keys(conditions)[index]
end

# The symbol of the condition that ended an evolution: the one in the record, `:tspan` at
# the end of the span of time, or else that of the solver's return code, such as
# `:MaxIters`.
function condition_that_ended(solution, record)
    record[] === nothing || return record[]
    solution.retcode == SciMLBase.ReturnCode.Success && return :tspan
    return Symbol(solution.retcode)
end
