@testitem "Exceptions record the relevant information" begin
    # In this package, exceptions are raised far from the calls that caused them inside a
    # formula.  Their messages have to name the problematic quantity itself, and the kind of
    # binary where one is involved.  This item prints each of the three and looks for those
    # names in the text, and for the call that the second message recommends.  A failure
    # means that a message has lost one of them.  Nothing else about the wording is checked.
    using PostNewtonian: MissingVariable, MissingApproximation, IncompatibleBinary
    using PostNewtonian: ADM, BinaryState

    message(e) = sprint(showerror, e)
    B = Binary{BinaryState{1,Float64}}

    missing_variable = message(MissingVariable(:Λ₁, B))
    @test occursin("MissingVariable", missing_variable)
    @test occursin("Λ₁", missing_variable)
    @test occursin(string(B), missing_variable)

    missing_approximation = message(MissingApproximation(:ℱ))
    @test occursin("MissingApproximation", missing_approximation)
    @test occursin("ℱ(binary, approximation)", missing_approximation)

    # The module stands in for a formula module, and the message has to name it twice:
    # once in front of the quantity, and once in front of the `iscompatible` to consult.
    # A domain may name a convention of the approximation, such as its coordinates, so the
    # message has to show the type of the approximation, which has the conventions in it.
    A = PNApproximation{(default=2//1,),ADM}
    incompatible = message(IncompatibleBinary(:ℱ, Base, B, A))
    @test occursin("IncompatibleBinary", incompatible)
    @test occursin("Base.ℱ", incompatible)
    @test occursin("Base.iscompatible", incompatible)
    @test occursin(string(B), incompatible)
    @test occursin("ADM", incompatible)
end
