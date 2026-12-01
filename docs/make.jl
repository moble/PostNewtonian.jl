# Run `julia --project=docs docs/make.jl` from the top directory to execute this script.
# Run `julia --project=docs docs/serve.jl` to build and serve the docs locally.

# Pretty-print the current time
using Dates
println("\n")
@info """Building docs starting at $(Dates.format(Dates.now(), "HH:MM:SS"))."""

start = time()  # We'll display the total after everything has finished

using PostNewtonian
using Symbolics  # To document the extension
using Documenter
using DocumenterCitations
using DocumenterInterLinks
using Revise

# When run via `docs/serve.jl`, this ensures that any changes in the docstrings are picked
# up without needing to restart the server.
Revise.revise()

include("local_notes.jl")

DocMeta.setdocmeta!(
    PostNewtonian, :DocTestSetup, :(using PostNewtonian); recursive=true, warn=false
)

bibliography = CitationBibliography(
    joinpath(@__DIR__, "src", "references.bib"); style=:numeric
)

# Add ability to link to other packages' docs.  The keys are the names of packages used in
# external references by this package's docs, and the values are the base URLs of the
# documentation for those packages.  Use these as, e.g., [`Base.copy`](@extref Julia).
links = InterLinks("Julia" => "https://docs.julialang.org/en/v1/")

# Titles for the numbered section directories under `docs/src`, such as `"10-Usage" =>
# "Usage"`, and overrides for page titles.  Every directory needs an entry here, or the
# build reports an error.
const titles = Dict("99-local_notes" => "Local Notes")

function recursively_list_pages(folder; path_prefix="")
    pages_list = Any[]
    for file ∈ readdir(folder)
        if file == "index.md"
            # We add index.md separately to make sure it is the first in the list
            continue
        end
        # this is the relative path according to our prefix, not @__DIR__, i.e., relative to `src`
        relpath = joinpath(path_prefix, file)
        # full path of the file
        fullpath = joinpath(folder, relpath)

        if isdir(fullpath)
            # If this is a folder, enter the recursion case
            subsection = recursively_list_pages(fullpath; path_prefix=relpath)

            # Ignore empty folders
            if length(subsection) > 0
                title = if haskey(titles, relpath)
                    titles[relpath]
                else
                    @error "Bad usage: '$relpath' does not have a title set. Fix in 'docs/make.jl'"
                    relpath
                end
                push!(pages_list, title => subsection)
            end

            continue
        end

        if splitext(file)[2] != ".md" # non .md files are ignored
            continue
        elseif haskey(titles, relpath) # case 'title => path'
            push!(pages_list, titles[relpath] => relpath)
        else # case 'title'
            push!(pages_list, relpath)
        end
    end

    return pages_list
end

function list_pages()
    root_dir = joinpath(@__DIR__, "src")
    pages_list = recursively_list_pages(root_dir)

    return ["index.md"; pages_list]
end

# The pages of the old documentation are listed by hand, followed by the private notes when
# they are present.  The old pages will be replaced by numbered pages, which `list_pages()`
# finds without a list, the notes among them.
old_pages = [
    "Introduction" => "index.md",
    "Interface" => [
        "interface/high-level.md",
        "Units" => "interface/units.md",
        #"interface/symbolics.md",
        "interface/differentiation.md",
        "interface/assorted_binaries.md",
        "Python" => "interface/python.md",
        "GWFrames" => "interface/gwframes.md",
    ],
    "Internals" => [
        "Code structure" => "internals/code_structure.md",
        "internals/pn_systems.md",
        "internals/fundamental_variables.md",
        "internals/derived_variables.md",
        "internals/pn_expressions.md",
        "internals/dynamics.md",
        "Waveforms" => "internals/waveforms.md",
        "internals/utilities.md",
    ],
    "Adding terms" => "adding_terms.md",
    "apps_and_scripts.md",
]
notes_pages = if isdir(notes_src)
    recursively_list_pages(notes_src; path_prefix="99-local_notes")
else
    []
end
pages =
    isempty(notes_pages) ? old_pages : [old_pages; titles["99-local_notes"] => notes_pages]

makedocs(;
    modules=[
        PostNewtonian, PostNewtonian.FundamentalVariables, PostNewtonian.DerivedVariables
    ],
    authors="Michael Boyle <michael.oliver.boyle@gmail.com> and contributors",
    repo=Documenter.Remotes.GitHub("moble", "PostNewtonian.jl"),
    sitename="PostNewtonian.jl",
    format=Documenter.HTML(;
        prettyurls=(!("local" in ARGS)),  # Use clean URLs, unless built as a "local" build
        edit_link="main",  # Link out to "main" branch on github
        canonical="https://moble.github.io/PostNewtonian.jl",
        assets=String["assets/citations.css", "assets/custom.css"],
        size_threshold_ignore=["50-api.md"],  # the API page is deliberately one long page
        size_threshold=400 * 2^10, # 400 KiB
        size_threshold_warn=200 * 2^10, # 200 KiB
        search_size_threshold_warn=1 * 2^20, # 1 MiB
    ),
    remotes=notes_remotes,
    pages=pages,
    plugins=[bibliography, links],
)

if get(ENV, "CI", "false") == "true"
    deploydocs(;
        repo="github.com/moble/PostNewtonian.jl", devbranch="main", push_preview=true
    )
else
    @info "Skipping docs deployment because CI environment variable is not set."
end

println("Docs built in ", time() - start, " seconds.\n")
