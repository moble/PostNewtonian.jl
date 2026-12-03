@testmodule SymbolicNumbers begin
    # A symbolic number type for the tests of the arithmetic.  A `Symbolic` records the
    # arithmetic that is done on it as an expression, and `value` carries that expression
    # out on numbers.  It combines with other symbolic numbers and with integers only: a
    # float or a rational that meets one is an error, so a computation that succeeds on
    # symbolic numbers has not brought in a float of its own.
    export Symbolic, value

    struct Symbolic <: Real
        expression::Any

        Symbolic(x::Union{Symbol,Expr,Integer,AbstractIrrational}) = new(x)
    end
    Symbolic(x::Symbolic) = x

    Base.promote_rule(::Type{Symbolic}, ::Type{<:Integer}) = Symbolic
    Base.zero(::Type{Symbolic}) = Symbolic(0)
    Base.one(::Type{Symbolic}) = Symbolic(1)

    recorded(f, arguments...) = Symbolic(Expr(:call, f, arguments...))
    for f ∈ (:+, :-, :*, :/)
        @eval Base.$f(a::Symbolic, b::Symbolic) = recorded($f, a.expression, b.expression)
    end
    for f ∈ (:-, :inv, :sqrt, :cbrt, :log, :exp)
        @eval Base.$f(a::Symbolic) = recorded($f, a.expression)
    end
    Base.:^(a::Symbolic, n::Integer) = recorded(^, a.expression, n)

    # The value of a symbolic number in the number type `T`, where `variables` gives the
    # value of each symbol.  Each recorded operation is carried out once, in the order in
    # which it was recorded.
    value(a::Symbolic, T, variables) = value(a.expression, T, variables)
    value(a::Symbol, T, variables) = T(variables[a])
    value(a::Union{Integer,AbstractIrrational}, T, variables) = T(a)
    function value(a::Expr, T, variables)
        f, arguments... = a.args
        f === (^) && return value(arguments[1], T, variables)^arguments[2]
        return f((value(argument, T, variables) for argument ∈ arguments)...)
    end
end

@testitem "The number type is found through complex numbers and arrays" begin
    # An exact number of a formula is evaluated in the real number type of whatever it
    # meets, and `numbertype` is the one function that finds that type.  This item gives it
    # a real number, a complex number, and arrays of both, in three float types and for a
    # dual number, and as a value and as a type.  The comparisons are exact, because the
    # answer is a type.  A wrong answer would evaluate a constant in the wrong precision,
    # which the items of `PNBase` would see as an error in the eighth digit or the
    # sixteenth.
    using PostNewtonian: numbertype
    using ForwardDiff: Dual
    using StaticArrays: SVector

    D = Dual{Nothing,Float64,2}
    for T ∈ (Float32, Float64, BigFloat, D, Int, Rational{Int})
        x = one(T)
        @test numbertype(x) === T
        @test numbertype(T) === T
        @test numbertype(complex(x)) === T
        @test numbertype([x, x]) === T
        @test numbertype([complex(x)]) === T
        @test numbertype(SVector(x, x, x)) === T
        @test numbertype(SVector{3,Complex{T}}) === T
        @test numbertype([[x], [x]]) === T
    end
    @test (@inferred numbertype(SVector(1.0f0 + 2im))) === Float32

    # A type that is no number has no answer, and the error says which type it was.
    @test_throws "`String`" numbertype("one")
    @test_throws ArgumentError numbertype(Tuple{Float64})
end

@testitem "A number without derivatives is returned as it is" begin
    # `primal` strips the derivatives from a number, so that a test of a value is written
    # once for every number type.  For a kind of number that has no derivatives the answer
    # is the number itself, which is compared here with `===`.  A dual number has no method
    # yet, because nothing in the package makes dual numbers yet, and the rule of the
    # rewrite is that what is not written has no methods.  The last test holds that line: a
    # method that returned a dual number unchanged would let a test of a value compare
    # derivatives as well.
    using PostNewtonian: primal
    using ForwardDiff: Dual

    for x ∈ (1.5, 1.5f0, big"1.5", 3, 3//2)
        @test primal(x) === x
    end
    @test_throws MethodError primal(Dual(1.5, 1.0))
end

@testitem "The symbolic number of the tests records and refuses" setup = [SymbolicNumbers] begin
    # The tests of the arithmetic evaluate formulas on the symbolic numbers of
    # `SymbolicNumbers`, so this item checks that type itself.  A symbolic number has to
    # record each operation, give the recorded value back exactly, and refuse a float or a
    # rational.  The value is compared with `==` against the same arithmetic written out,
    # which is exact because both carry out the same operations in the same order.
    using .SymbolicNumbers: Symbolic, value

    x, y = Symbolic(:x), Symbolic(:y)
    variables = (x=1.25, y=-0.75)

    f(x, y) = sqrt(x * x + 2) / (3 - y)^2 + log(x) * exp(y) - cbrt(x) + inv(x)
    @test value(f(x, y), Float64, variables) == f(1.25, -0.75)
    @test value(f(x, y), BigFloat, variables) == f(big"1.25", big"-0.75")
    @test value(Symbolic(π) * x, Float64, variables) == π * 1.25

    @test_throws ErrorException x + 1.5
    @test_throws ErrorException 1.5f0 * x
    @test_throws ErrorException x * (3//2)
    @test_throws MethodError convert(Symbolic, 1.5)
    @test_throws MethodError convert(Symbolic, 3//2)
end
