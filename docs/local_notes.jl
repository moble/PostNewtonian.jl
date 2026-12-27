# Conditionally include private local notes when building docs.  The directory
# `docs/src/99-local_notes` should be a symlink into a private notes git repo.  Its pages
# are picked up by `list_pages()` in `make.jl` like any other numbered section, so all this
# file has to supply is a remote for the notes repo: Documenter refuses to build pages that
# lie outside every git repository it knows about.  When the directory is absent (e.g., in
# CI), `notes_remotes` is empty and the build proceeds normally.

notes_src = joinpath(@__DIR__, "src", "99-local_notes")

notes_remotes = if isdir(notes_src)
    notes_root = readchomp(`git -C $(realpath(notes_src)) rev-parse --show-toplevel`)
    notes_remote_url = readchomp(`git -C $notes_root remote get-url origin`)
    # Parse both SSH (git@github.com:user/repo.git) and HTTPS (https://github.com/user/repo.git)
    notes_slug = replace(notes_remote_url, r"^.*github\.com[:/]" => "", r"\.git$" => "")
    Dict(notes_root => Documenter.Remotes.GitHub(notes_slug))
else
    Dict()
end
