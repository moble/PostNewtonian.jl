# The sources of pages that are test items

Each Julia file here is the source, written for Literate.jl, of one
page of the documentation, and the code in it is one test item.
`docs/make_literate.jl` converts the file into a page of `docs/src` at
the same relative path, so `50-Physics_tests/02-name.jl` becomes
`docs/src/50-Physics_tests/02-name.md`.  Git ignores every page of
that directory except its overview, because the others are generated.
The test runners find the test item in the source and run it, and its
code is shown on the page without being run.

A source begins with its prose in an `md"""…"""` string, in which the
claim of the page is stated first, in a summary box.  The body of the
test item follows.  The body is not indented, so that it reads as
ordinary code on the page.  The formatter would indent it, so these
files are listed under `ignore` in `.JuliaFormatter.toml`.  Three
kinds of line are needed.

- The line `using TestItems: @testitem`, the line that opens the test
  item, and the `end` that closes it each end in `#hide`.  Documenter
  evaluates such a line but leaves it out of the page.
- Each run of code that is followed by prose ends with a line `#+`.
  Documenter then evaluates the whole test item as one block, and
  `@testitem` discards its body, so its code does not run while the
  documentation is built.
- The prose between runs of code is written in comments, each line of
  which begins with `#` and a space, and Literate turns them into
  text.

The pages of SphericalFunctions.jl that compare conventions are made
in the same way, and each of these lines is explained at length on
its page "Literate TestItems".
