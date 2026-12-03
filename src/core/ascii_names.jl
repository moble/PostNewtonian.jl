# Translate between Unicode and ASCII spellings of variable or keyword names

"""
    ascii_name(name::Symbol)

The ASCII spelling of a name, as in `ascii_name(:M₁) == :M1`.

Every Unicode name that a user may have to type has one ASCII spelling in the whole package.
A spelling is a method for the name, as in `ascii_name(::Val{:M₁}) = :M1`.  A quantity that
is defined with two names, as in `@variable M₁, M1` or `@variable χ₁, chi1`, records the
pair in that way, and the keywords that are not quantities, such as `ℓₘₐₓ`, are given
theirs in the same way.  The second name is always pure ASCII.  It may be a longer name
and not a transliteration, and the first name may be ASCII already.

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
            "the name `$name` has no ASCII spelling; a quantity is given one by its " *
            "definition, as in `@variable $name, ascii_spelling`",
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
