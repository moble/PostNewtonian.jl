# The package's own expressions: its choice of formula for each quantity, made of the
# papers' series.

"""
    PNExpressions

The formula module of the package's own expressions: its choice of formula for each quantity
that a scheme or a waveform needs, made of the papers' series.

Each expression names the papers' expressions with their modules in front, so that a reader
sees at once which papers it is made of, and the series are added and truncated once.
Coefficients from papers do not appear here.  Apart from PN orders, such as those of the
complete orders and of `terms`, the one number that is not an integer is `π`, in the factor
`√(16π / 5)` of the normalization of the strain, which is the package's own convention.  The
domain of this module is every binary, because the formula of each paper checks the domain
of that paper.

These are the expressions, with the papers from which each is made:

* [`ℰ`](@ref): [Blanchet2013](@citet), [BoheEtAl2012](@citet), [BoheEtAl2015](@citet),
  [Marsat2014](@citet), [BiniDamour2013b](@citet), [VinesEtAl2011](@citet).
* [`ℱ`](@ref): [Blanchet2024](@citet), [MarsatEtAl2013](@citet), [BoheEtAl2015](@citet),
  [Marsat2014](@citet), [Fujita2012](@citet), [VinesEtAl2011](@citet).
* [`γₚₙ`](@ref), [`r`](@ref): [BoheEtAl2012](@citet), [BoheEtAl2015](@citet),
  [Marsat2014](@citet).
* [`Ω⃗ᵪ₁`](@ref), [`Ω⃗ᵪ₂`](@ref): [BoheEtAl2012](@citet), [Kidder1995](@citet),
  [Racine2008](@citet).
* [`Ω⃗ₚ`](@ref): [BoheEtAl2012](@citet), [Racine2008](@citet).
* [`Ṁ₁`](@ref), [`Ṁ₂`](@ref), [`Ṡ₁`](@ref), [`Ṡ₂`](@ref), [`χ⃗̇ₐ₁`](@ref), [`χ⃗̇ₐ₂`](@ref):
  [Alvi2001](@citet).
* [`h`](@ref): [Blanchet2013](@citet), [BlanchetEtAl2023c](@citet), [FayeEtAl2014](@citet),
  [Favata2008](@citet), [BoyleEtAl2014](@citet).
* [`Ψ_M`](@ref): [MitmanEtAl2022](@citet).
* [`Ω_ISCO`](@ref): [HannaEtAl2008](@citet).
* [`τ`](@ref): the first terms of [`ℰ`](@ref) and [`ℱ`](@ref), which give the result of
  [Peters1964](@citet).
* [`Ω_ud₊`](@ref), [`Ω_ud₋`](@ref): [GerosaEtAl2015b](@citet).

The module also defines the package's default for each symbol that a paper leaves open, and
the form of [`PNApproximation`](@ref) that starts from those defaults.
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
