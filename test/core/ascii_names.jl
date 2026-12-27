@testitem "A name has an ASCII spelling only if it is ASCII or was given one" begin
    # Keywords and the names of fields are looked up by spelling, so that a caller who
    # cannot type `M₁` can write `M1`.  The pair is recorded by the definition of the
    # quantity, as two methods, and this item adds a pair in the same way.  It checks the
    # lookup in both directions, that an ASCII name is its own spelling, and that a name
    # with no spelling raises an error that names it and shows how one is given.  A
    # made-up spelling in place of that error would send a keyword to the wrong quantity.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    PostNewtonian.ascii_name(::Val{:ϖ₁}) = :varpi1
    PostNewtonian.unicode_name(::Val{:varpi1}) = :ϖ₁

    @test ascii_name(:ϖ₁) === :varpi1
    @test unicode_name(:varpi1) === :ϖ₁
    @test ascii_name(:not_a_quantity) === :not_a_quantity
    @test unicode_name(:not_a_quantity) === :not_a_quantity
    @test unicode_name(:ϖ₁) === :ϖ₁

    message = try
        ascii_name(:ϖ₂)
    catch e
        sprint(showerror, e)
    end
    @test occursin("ϖ₂", message)
    @test occursin("@variable", message)
    @test_throws ArgumentError ascii_name(:ϖ₂)
end
