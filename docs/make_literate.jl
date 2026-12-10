# Convert each Literate source in `docs/literate_input` into a page of `docs/src` at the
# same relative path.  `make.jl` includes this file before it lists the pages.

literate_input = joinpath(@__DIR__, "literate_input")
docs_src = joinpath(@__DIR__, "src")

# A page whose source was renamed or deleted would stay in the navigation, so every page
# that Literate generated, which has an `EditURL` into `literate_input`, is deleted first.
for (root, _, files) ∈ walkdir(docs_src), file ∈ files
    endswith(file, ".md") || continue
    page = joinpath(root, file)
    occursin(r"EditURL = \".*literate_input/", read(page, String)) && rm(page)
end

# The code is not executed here, because the test runners run it.
for (root, _, files) ∈ walkdir(literate_input), file ∈ files
    endswith(file, ".jl") || continue
    Literate.markdown(
        joinpath(root, file),
        joinpath(docs_src, relpath(root, literate_input));
        flavor=Literate.DocumenterFlavor(),
        mdstrings=true,
        execute=false,
    )
end
