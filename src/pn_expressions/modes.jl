# `h[ℓ, m]`, the modes of the strain in the co-orbital frame.
#
# The family is written once for every `(ℓ, m)`, from the papers' modes.  This is the one
# place where the package's conventions for the strain are applied: the stored strain is `r
# h` with `G = c = 1`, in the unit of the masses, with the sign of the output of SpEC, the
# code of the SXS collaboration, whose conventions Scri.jl documents.  Where two papers
# normalize their modes differently, each is converted where it enters the sum.
