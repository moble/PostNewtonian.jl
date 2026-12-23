# Translate between Unicode and ASCII spellings of variable or keyword names

"""
    ascii_name(name::Symbol)

The ASCII spelling of a name, as in `ascii_name(:M₁) == :M1`.

Every Unicode name that a user may have to type has one ASCII spelling in the whole package.
A spelling is a method for the name, as in `ascii_name(::Val{:M₁}) = :M1`.  A quantity that
is defined with two names, as in `@variable M₁, M1` or `@variable χ₁, chi1`, records the
pair in that way, and the keywords that are not quantities, such as `δₘₐₓ`, are given
theirs in the same way, at the end of the file of this function.  The second name is always
pure ASCII.  It may be a longer name and not a transliteration, and the first name may be
ASCII already.

The label of an equation is not a spelling: it is given with the keyword `eq`, and it is not
recorded here.  A name that already is pure-ASCII and has no method is its own spelling, and
a Unicode name with no spelling is an error.  The inverse is [`unicode_name`](@ref).

A package that defines quantities of its own adds methods for their names, which is why the
spellings are methods and not a table.
"""
function ascii_name end
ascii_name(name::Symbol) = ascii_name(Val(name))
function ascii_name(::Val{name}) where {name}
    isascii(String(name)) || throw(
        ArgumentError(
            "\nThe name `$name` does not have an ASCII spelling.  A quantity\n" *
            "should be given one when it is defined, as in\n" *
            "`@variable $name, ascii_spelling`.\n" *
            "See the docstring of `ascii_name`.",
        ),
    )
    return name
end

"""
    unicode_name(name::Symbol)

The Unicode name whose ASCII spelling is `name`, as in `unicode_name(:M1) == :M₁`.

This is the inverse of [`ascii_name`](@ref), written by the same declarations.  A name that
is no ASCII spelling of another is returned as it is, so a function that accepts keywords in
either spelling passes each through this one.
"""
function unicode_name end
unicode_name(name::Symbol) = unicode_name(Val(name))
unicode_name(::Val{name}) where {name} = name

# The spellings of the keywords that are not quantities, which a quantity's definition
# would otherwise record.
for (name, spelling) ∈ (
    :Λ => :Lambda,
    :κ => :kappa,
    :λ => :lambda,
    :δₘₐₓ => :delta_max,
    :χₘₐₓ => :chi_max,
    :χ => :chi,
    :θ => :theta,
    :ϕ => :phi,
)
    @eval ascii_name(::Val{$(QuoteNode(name))}) = $(QuoteNode(spelling))
    @eval unicode_name(::Val{$(QuoteNode(spelling))}) = $(QuoteNode(name))
end

"""
    @ascii_keywords function f(positional...; keywords...)
        ⋮
    end

Accept each keyword of a method in either of its spellings, as in `f(; M₁=1)` or
`f(; M1=1)`.

The spelling of a keyword is [`ascii_name`](@ref) of its name.  Each keyword whose spelling
differs from its name is accepted under both, and giving it under both, or under neither
when it does not have a default, raises an `ArgumentError`.  The defaults are evaluated in
order, after the keywords before them are settled, so a default may name an earlier
keyword by its first name.  A trailing `keywords...` collects the other keywords as it
does without the macro.  A docstring in front of the macro is attached to the method, and
the short form of a definition, `f(; M₁) = …`, is accepted as well.  A keyword cannot be
written with a type annotation, as `v::Real=1` is.

This is how a state type's keyword constructor is written, as in
`@ascii_keywords Quasicircular(; M₁, M₂, χ₁ˡ=0, χ₂ˡ=0, v, Φ=0) = …`.
"""
macro ascii_keywords(definition)
    return esc(:(Core.@__doc__ $(ascii_keywords(definition))))
end

"""
    NotGiven()

The default of a keyword under [`@ascii_keywords`](@ref), which stands for a keyword that
the caller did not give.
"""
struct NotGiven end

# The value of a keyword that may be given under its name `k` or its spelling `a`, for the
# method of the function `f`.
spelled(k, value, a, ::NotGiven, f) = value
spelled(k, ::NotGiven, a, value, f) = value
function spelled(k, ::NotGiven, a, ::NotGiven, f)
    return throw(
        ArgumentError(
            "\nA keyword that is required was not given.\n" *
            "Keyword: `$k` or `$a`.\n" *
            "See the docstring of `$f`.",
        ),
    )
end
function spelled(k, value₁, a, value₂, f)
    return throw(
        ArgumentError(
            "\nA keyword was given in both of its spellings.\n" *
            "Keyword: `$k` and `$a`.\n" *
            "See the docstring of `$f`.",
        ),
    )
end

# The definition of a method that accepts each keyword in either spelling, with the
# default `NotGiven()` for each keyword that is settled in order in a `let` of the body.
function ascii_keywords(definition)
    function refused()
        return throw(
            ArgumentError(
                "\n`@ascii_keywords` is applied to the definition of a method\n" *
                "with keywords that don't have type annotations, as in\n" *
                "`@ascii_keywords f(; M₁, v=1//5) = …`.\n" *
                "See the docstring of `@ascii_keywords`.",
            ),
        )
    end
    Meta.isexpr(definition, (:function, :(=)), 2) || refused()
    signature, body = definition.args
    call = signature
    while Meta.isexpr(call, :where)
        call = call.args[1]
    end
    (Meta.isexpr(call, :call) && Meta.isexpr(get(call.args, 2, nothing), :parameters)) ||
        refused()
    name = call.args[1]
    f = QuoteNode(Symbol(Meta.isexpr(name, :curly) ? name.args[1] : name))
    declared, settled = Any[], Any[]
    for keyword ∈ call.args[2].args
        if Meta.isexpr(keyword, :...)
            push!(declared, keyword)
            continue
        end
        k, default = if keyword isa Symbol
            keyword, nothing
        elseif Meta.isexpr(keyword, :kw, 2) && keyword.args[1] isa Symbol
            keyword.args[1], keyword.args[2]
        else
            refused()
        end
        a = ascii_name(k)
        if a === k
            # A keyword without a second spelling is Julia's own, unless its default is
            # to be evaluated after the keywords before it are settled.
            if default === nothing
                push!(declared, k)
            else
                push!(declared, Expr(:kw, k, :($NotGiven())))
                push!(settled, :($k = $k isa $NotGiven ? $default : $k))
            end
            continue
        end
        push!(declared, Expr(:kw, k, :($NotGiven())), Expr(:kw, a, :($NotGiven())))
        given = :($spelled($(QuoteNode(k)), $k, $(QuoteNode(a)), $a, $f))
        push!(
            settled,
            if default === nothing
                :($k = $given)
            else
                :($k = $k isa $NotGiven && $a isa $NotGiven ? $default : $given)
            end,
        )
    end
    call.args[2] = Expr(:parameters, declared...)
    isempty(settled) && return definition
    wrapped = Expr(:let, Expr(:block, settled...), body)
    return Expr(definition.head, signature, Expr(:block, wrapped))
end
