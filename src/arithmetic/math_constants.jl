# The irrational constants that papers print, such as `ζ(3)` and `γₑ`.

Base.@irrational γₑ 0.57721566490153286061 euler

"""
    γₑ

Euler's constant, ``γ_\\text{E} ≈ 0.5772``, which papers also write as ``γ`` or ``C``.

It is an irrational constant, as `π` is, so in a formula it stays exact until it is combined
with an inexact number.
"""
γₑ

# Apéry's series, ζ(3) = (5/2) Σₙ (-1)ⁿ⁻¹ / (n³ C(2n, n)), in which each term is about a
# quarter of the one before.  It is summed with 64 bits to spare and then rounded.
function apery_series()
    target = precision(BigFloat)
    value = setprecision(BigFloat, target + 64) do
        term = total = BigFloat(1) / 2
        n = 1
        while abs(term) > eps(total)
            term *= -BigFloat(n)^3 / (2 * BigFloat(n + 1)^2 * (2n + 1))
            total += term
            n += 1
        end
        return 5 * total / 2
    end
    return BigFloat(value; precision=target)
end

Base.@irrational ζ3 1.2020569031595942 apery_series()

"""
    ζ(n)

The value ``ζ(n)`` of the Riemann zeta function, as an exact number, so that a formula can
have `ζ(3)` as its paper prints it.

Only ``ζ(3) ≈ 1.2021``, which is Apéry's constant, is defined, because no paper transcribed
so far prints another value that is not a rational multiple of a power of ``π``.  Any other
argument raises an error.
"""
function ζ(n::Integer)
    n == 3 || throw(
        ArgumentError(
            "\nOnly ζ(3) is defined, because no paper transcribed so far\n" *
            "prints another value that is not a rational multiple of a\n" *
            "power of π.\n" *
            "Got ζ($n).\n" *
            "See the docstring of `ζ`.",
        ),
    )
    return ζ3
end
