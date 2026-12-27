@testitem "The power of a PNTerm follows from the powers of its factors" begin
    # A `PNTerm{O,k}` is the coefficient of `1/c^k` in a series that is truncated at the PN
    # order `O`.  Both are in the type, so that the compiler knows where each term of a
    # formula belongs in its series.  The powers add in a product, subtract in a ratio, and
    # are multiplied by the exponent of a whole power, and the coefficient is whatever the
    # same operation gives on plain numbers.  Each result is compared with `===`, which
    # compares the type, and so `O` and `k`, as well as the coefficient.  `@inferred` fails
    # if the compiler could not work out the type, which would move the bookkeeping of
    # powers to when the code runs.
    using PostNewtonian: PNTerm

    O = 2//1
    v, x, c = PNTerm{O,1}(0.3), PNTerm{O,2}(0.09), PNTerm{O,-1}(1.0)

    @test (@inferred v * x) === PNTerm{O,3}(0.3 * 0.09)
    @test (@inferred x / v) === PNTerm{O,1}(0.09 / 0.3)
    @test (@inferred inv(v)) === PNTerm{O,-1}(inv(0.3))
    @test (@inferred 3 * x) === PNTerm{O,2}(3 * 0.09)
    @test (@inferred x * 3) === PNTerm{O,2}(0.09 * 3)
    @test (@inferred x / 3) === PNTerm{O,2}(0.09 / 3)
    @test (@inferred 3 / x) === PNTerm{O,-2}(3 / 0.09)
    @test (@inferred -x) === PNTerm{O,2}(-0.09)
    @test (@inferred +x) === x
    @test (@inferred conj(PNTerm{O,1}(1 + 2im))) === PNTerm{O,1}(1 - 2im)
    @test (@inferred c^2 * x) === PNTerm{O,0}(0.09)

    # A whole power, where the exponent is a literal and where it is a constant.
    cube(x) = x^3
    inverse_square(x) = x^-2
    raised(x) = (n=5; x^n)
    @test (@inferred cube(x)) === PNTerm{O,6}(0.09^3)
    @test (@inferred inverse_square(x)) === PNTerm{O,-4}(0.09^-2)
    @test (@inferred raised(x)) === PNTerm{O,10}(0.09^Int(5))
    @test x^0 === PNTerm{O,0}(1.0)

    # A root divides the power, and a ratio in the exponent is a root and a whole power.
    @test (@inferred sqrt(x)) === PNTerm{O,1}(sqrt(0.09))
    @test (@inferred cbrt(PNTerm{O,6}(0.09))) === PNTerm{O,2}(cbrt(0.09))
    @test x^(3//2) === PNTerm{O,3}(sqrt(0.09)^3)
    @test x^(4//2) === PNTerm{O,4}(0.09^2)

    # The logarithm of a term is a plain number, so that `x^4 * log(x)` has the power of
    # `x^4`, which is how a paper counts it.
    @test log(x) === log(0.09)
    @test x^4 * log(x) === PNTerm{O,8}(0.09^4 * log(0.09))
end

@testitem "A PNTerm keeps its coefficient when its power is beyond its PN order" begin
    # A series at the PN order `O` keeps the powers of `1/c` up to `2O`, so at 1PN it keeps
    # them up to 2.  The square of `x` has the power 4 there, which is beyond what a 1PN
    # series keeps.  The term is not dropped, because a factor of `c^2` brings it back to
    # the power 2, and a formula may apply that factor afterwards.  A term is dropped only
    # where it is added to something.  This item checks that the coefficient survives, and
    # that the PN order of a result is the higher of the PN orders of its operands, with
    # `1//0`, at which no term is dropped, above every other.
    using PostNewtonian: PNTerm

    x, c = PNTerm{1//1,2}(0.09), PNTerm{1//1,-1}(1.0)
    @test x^2 === PNTerm{1//1,4}(0.09^2)
    @test c^2 * x^2 === PNTerm{1//1,2}(0.09^2)

    low, high, every = PNTerm{1//1,1}(2.0), PNTerm{7//2,1}(3.0), PNTerm{1//0,1}(5.0)
    @test low * high === PNTerm{7//2,2}(6.0)
    @test high / low === PNTerm{7//2,0}(1.5)
    @test low * every === PNTerm{1//0,2}(10.0)
    @test every / high === PNTerm{1//0,0}(5.0 / 3.0)
end

@testitem "The coefficient of a term may be a vector" begin
    # A spin and the unit vectors of the orbit are vectors that have a power of `1/c`, so
    # the coefficient of a term may be a vector, and the dot product and the cross product
    # add the powers as the ordinary product does.  The results are compared exactly with
    # the same products of the plain vectors.
    using PostNewtonian: PNTerm
    using LinearAlgebra: ⋅, ×
    using StaticArrays: SVector

    O = 7//2
    a, b = SVector(1.0, 2.0, 3.0), SVector(-0.5, 0.25, 4.0)
    S, n = PNTerm{O,1}(a), PNTerm{O,2}(b)

    @test (@inferred S ⋅ n) === PNTerm{O,3}(a ⋅ b)
    @test (@inferred S × n) === PNTerm{O,3}(a × b)
    @test (@inferred S ⋅ b) === PNTerm{O,1}(a ⋅ b)
    @test (@inferred a × n) === PNTerm{O,2}(a × b)
    @test (@inferred 2 * S) === PNTerm{O,1}(2 * a)
    @test (@inferred S / 2) === PNTerm{O,1}(a / 2)
    @test (@inferred PNTerm{O,2}(0.5) * S) === PNTerm{O,3}(0.5 * a)
    @test (@inferred a * PNTerm{O,2}(0.5)) === PNTerm{O,2}(a * 0.5)
end

@testitem "Anything not a term of a series in 1/c is an error" begin
    # A series here has whole powers of `1/c`, so the square root of a term with an odd
    # power is not one of its terms, and neither is the cube root of a term whose power 3
    # does not divide.  Each is an error that says so.  The type itself refuses a PN order
    # that is not a `Rational{Int}` and a power that is not an `Int`, because two spellings
    # of one PN order would otherwise be two types that do not combine.
    using PostNewtonian: PNTerm

    v, x = PNTerm{2//1,1}(0.3), PNTerm{2//1,2}(0.09)
    @test_throws "square root of a term in 1/c^1" sqrt(v)
    @test_throws "cube root of a term in 1/c^2" cbrt(x)
    @test_throws ArgumentError v^(3//2)
    @test_throws MethodError x^0.5

    @test_throws ArgumentError PNTerm{2,1}(0.3)
    @test_throws ArgumentError PNTerm{2.0,1}(0.3)
    @test_throws ArgumentError PNTerm{2//1,1.0}(0.3)
    @test_throws ArgumentError PNTerm{2//1,Int8(1)}(0.3)
end
