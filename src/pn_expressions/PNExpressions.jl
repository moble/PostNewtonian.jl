# The package's own expressions: its choice of formula for each quantity, made of the
# papers' series.
#
# Each expression names the papers' expressions with their modules in front, so that a
# reader sees at once which papers it is made of, and the series are added and truncated
# once.  No coefficient from a paper appears here.  The one number that is not an integer is
# the normalization of the strain, which is the package's own convention, in `modes.jl`.
module PNExpressions

include("choices.jl")
include("binding_energy.jl")
include("flux.jl")
include("absorption.jl")
include("precession.jl")
include("separation.jl")
include("modes.jl")
include("supermomentum.jl")
include("merger_estimates.jl")
include("up_down_instability.jl")

end
