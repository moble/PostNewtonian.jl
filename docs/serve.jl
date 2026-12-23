# This simply uses `make.jl` in this directory to build the docs, then serves them locally.
# Run `julia --project=docs docs/serve.jl` from the top directory to execute this script.

import LiveServer: servedocs

# LiveServer does not follow symlinks when it watches for changes, so the private notes
# directory is watched through its real path.  When the symlink is absent, nothing extra is
# watched.
notes_dir = joinpath("docs", "src", "99-local_notes")

# With `literate_dir`, a change to a Literate source starts a rebuild, and a change to the
# page generated from it does not, so the rebuild does not start another.
servedocs(;
    include_dirs=["src/"; isdir(notes_dir) ? [realpath(notes_dir)] : String[]],
    include_files=[joinpath("docs", "make_literate.jl")],
    literate_dir=joinpath("docs", "literate_input"),
    launch_browser=true,
)
