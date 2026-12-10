# The package's own expressions: its choice of formula for each quantity, made of the
# papers' series.

"""
    PNExpressions

The formula module of the package's own expressions: its choice of formula for each
quantity that a scheme or a waveform needs, made of the papers' series.

Each expression names the papers' expressions with their modules in front, so that a reader
sees at once which papers it is made of, and the series are added and truncated once.
Coefficients from papers do not appear here.  Apart from the declared complete orders, the
one number that is not an integer is the normalization of the strain, which is the
package's own convention.  The domain of this module is every binary, because the formula
of each paper checks the domain of that paper.

The module also defines the package's default for each symbol that a paper leaves open,
and the form of [`PNApproximation`](@ref) that starts from those defaults.
"""
@formulas module PNExpressions

iscompatible(binary, approximation) = true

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
