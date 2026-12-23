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

@testitem "`@ascii_keywords` accepts each keyword in either spelling" begin
    # `@ascii_keywords` lets a method be called with each keyword under its name or its
    # ASCII spelling, as in `M₁=1` or `M1=1`.  The toy method below has a required
    # keyword, `M₁`, a keyword with a default that names the earlier one, `χ₁ˡ`, a keyword
    # that is its own spelling, `v`, and a trailing splat.  This item checks, exactly,
    # that either spelling gives the same value; that the default applies only when the
    # keyword is given in neither spelling, and sees the earlier keyword settled; that
    # the splat collects the rest; that the result is inferred; that a docstring in front
    # attaches; and that a keyword given in neither spelling, or in both, raises an
    # `ArgumentError` that names both spellings and the method.  A failure means that a
    # caller who types `M1` would reach a different value, or none, from one who types
    # `M₁`.
    using PostNewtonian: @ascii_keywords
    using Test: @inferred

    """
        toy(x; M₁, χ₁ˡ=M₁/2, v=0, rest...)

    A toy method.
    """
    @ascii_keywords toy(x; M₁, χ₁ˡ=M₁ / 2, v=0, rest...) = (x, M₁, χ₁ˡ, v, values(rest))

    @test toy(1; M₁=2) === toy(1; M1=2) === (1, 2, 1.0, 0, (;))
    @test toy(1; M1=2, chi1_ell=3) === toy(1; M₁=2, χ₁ˡ=3) === (1, 2, 3, 0, (;))
    @test toy(1; M1=2, v=4, w=5) === (1, 2, 1.0, 4, (w=5,))
    @test (@inferred toy(1; M1=2, χ₁ˡ=3)) === (1, 2, 3, 0, (;))
    @test (@inferred toy(1.0; M₁=2.0)) === (1.0, 2.0, 1.0, 0, (;))
    @test Docs.hasdoc(@__MODULE__, :toy)

    @test_throws ArgumentError toy(1)
    @test_throws "not given.\nKeyword: `M₁` or `M1`." toy(1)
    @test_throws "See the docstring of `toy`." toy(1)
    @test_throws "both of its spellings.\nKeyword: `M₁` and `M1`." toy(1; M₁=2, M1=2)
    @test_throws "Keyword: `χ₁ˡ` and `chi1_ell`." toy(1; M₁=2, χ₁ˡ=1, chi1_ell=1)
end

@testitem "`@ascii_keywords` refuses what it cannot rewrite" begin
    # The macro rewrites the keywords of a method's definition, so it refuses anything
    # else, such as a method without keywords, an assignment, or a keyword with a type
    # annotation, with an `ArgumentError` when the macro is expanded, and so does a
    # keyword whose Unicode name doesn't have an ASCII spelling.  It also accepts the long
    # form of a definition, with positional arguments that have defaults and a `where`
    # clause.  The comparisons are exact.  A failure means that a definition would be
    # changed silently into something else, or that a keyword could be reached in only
    # one spelling.
    using PostNewtonian: @ascii_keywords

    expand(ex) = macroexpand(@__MODULE__, ex)
    @test_throws "applied to the definition of a method" expand(:(@ascii_keywords f(x) = x))
    @test_throws "applied to the definition of a method" expand(:(@ascii_keywords x = 1))
    @test_throws "type annotations" expand(:(@ascii_keywords f(; v::Real=1) = v))
    @test_throws "does not have an ASCII spelling" expand(:(@ascii_keywords f(; ϖ₉) = ϖ₉))

    @ascii_keywords function long(::Type{T}=Float64; Λ, κ=1) where {T}
        return T(Λ + κ)
    end
    @test long(; Lambda=2) === long(; Λ=2) === 3.0
    @test long(Float32; Λ=2, kappa=3) === 5.0f0
end
