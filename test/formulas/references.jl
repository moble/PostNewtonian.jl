@testitem "A reference module has exact arithmetic and few names" setup = [ToyFormulas] begin
    # A reference module is a bare module with the package's arithmetic in place of
    # Julia's, so that `1 / 3` is a rational and `4π` stays exact until it meets a number
    # of the binary.  This item makes one and reads it: the numbers are exact, the
    # functions of `Base` are absent unless the module asks for them, and the names that a
    # module extends with methods of its own are the package's functions.  `iscompatible`
    # is the exception, because each module defines its own.
    #
    # Code can also reach a module through its `eval` and its `include`, which
    # `@pn_reference` does not see, so the module's own versions of both make the same
    # check for decimals.  Every comparison is exact.
    using PostNewtonian: PostNewtonian, @pn_reference, PNBase

    @pn_reference module Bare
    iscompatible(binary, approximation) = true
    const third = 1 / 3
    const circle = 4π
    const zero = Base.sin(0)
    end

    @test Bare.third === 1//3
    @test !(Bare.circle isa AbstractFloat)
    @test PNBase.inexact(Float64, Bare.circle) === 4 * Float64(π)
    @test PNBase.inexact(BigFloat, Bare.circle) == 4 * big(π)
    @test Bare.zero === 0.0

    @test getglobal(Bare, :/) === PNBase.:/
    @test isdefined(Bare, :ln) && isdefined(Bare, :terms)
    @test !isdefined(Bare, :sin) && !isdefined(Bare, :log) && !isdefined(Bare, :sqrt)
    @test Base.ispublic(@__MODULE__, :Bare)

    @test parentmodule(Bare.iscompatible) === Bare
    for extended ∈ (:c⁻¹exponent, :order_name, :complete_order)
        @test getglobal(Bare, extended) === getglobal(PostNewtonian, extended)
    end
    @test getglobal(Bare, :√) === PNBase.:√

    Bare.eval(:(const quarter = 1 / 4))
    @test Bare.quarter === 1//4
    @test_throws "the decimal literal `0.5`" Bare.eval(:(const half = 0.5))

    directory = mktempdir()
    sound, unsound = joinpath(directory, "sound.jl"), joinpath(directory, "unsound.jl")
    write(sound, "const fifth = 1 / 5\n")
    write(unsound, "const tenth = 0.1\n")
    Bare.include(sound)
    @test Bare.fifth === 1//5
    @test_throws "the decimal literal `0.1`" Bare.include(unsound)
    @test_throws "the decimal literal `0.1`" Bare.include(identity, unsound)
    @test !isdefined(Bare, :tenth)
end
