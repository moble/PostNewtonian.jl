module PostNewtonian

# Numbers and series; nothing here refers to a binary.
include("arithmetic/PNBase.jl")
include("arithmetic/numbers.jl")
include("arithmetic/math_constants.jl")
include("arithmetic/PNTerm.jl")
include("arithmetic/PNExpansion.jl")
include("arithmetic/truncated_series.jl")

# The objects that the rest of the package passes around; nothing here is physics.
include("core/errors.jl")
include("core/Binary.jl")
include("core/binary_traits.jl")
include("core/Approximation.jl")
include("core/ascii_names.jl")

# The language in which a formula is written; formulas are not actually written here.
include("formulas/quantity_types.jl")
include("formulas/definitions.jl")
include("formulas/references.jl")
include("formulas/derivatives.jl")

# The shared vocabulary.  These are general definitions; state types don't get used yet.
include("variables/Variables.jl")

# The kinds of binary.  Only a state's own file refers to its fields; enough `Variable`
# methods should be defined here that everything necessary will be available through them.
include("binaries/Quasicircular.jl")
include("binaries/Quasispherical.jl")
include("binaries/bodies.jl")
include("binaries/validity.jl")
include("binaries/check_state.jl")
include("binaries/relations.jl")
include("binaries/construction.jl")
include("binaries/examples.jl")

# One file for each source, in order of publication.
include("references/Kidder1995.jl")
include("references/WillWiseman1996.jl")
include("references/Alvi2001.jl")
include("references/HannaEtAl2008.jl")
include("references/Racine2008.jl")
include("references/Favata2008.jl")
include("references/VinesEtAl2011.jl")
include("references/FayeEtAl2012a.jl")
include("references/BuonannoEtAl2012.jl")
include("references/Fujita2012.jl")
include("references/BoheEtAl2012.jl")
include("references/JaranowskiSchafer2013.jl")
include("references/BiniDamour2013a.jl")
include("references/MarsatEtAl2013.jl")
include("references/Blanchet2013.jl")
include("references/BiniDamour2013b.jl")
include("references/FayeEtAl2014.jl")
include("references/BoyleEtAl2014.jl")
include("references/Marsat2014.jl")
include("references/BoheEtAl2015.jl")
include("references/GerosaEtAl2015b.jl")
include("references/BiniEtAl2020b.jl")
include("references/BiniEtAl2020c.jl")
include("references/MitmanEtAl2022.jl")
include("references/BlanchetEtAl2023c.jl")
include("references/Blanchet2024.jl")
include("references/PortoRiva2026.jl")

# The package's choice of formula for each quantity.  These should just come from the
# references above; there shouldn't be any new formulas or variables defined here.
include("pn_expressions/PNExpressions.jl")

# Schemes for evolving a binary.  We're well past the point where new formulas or variables
# should be defined.  Expressions should come from above as well.
include("schemes/Scheme.jl")
include("schemes/TaylorT/TaylorT.jl")
include("schemes/TaylorT/rates.jl")
include("schemes/TaylorT/termination.jl")

# Higher-level interfaces that just call out to the relevant scheme.
include("evolution/defaults.jl")
include("evolution/termination.jl")
include("evolution/problem.jl")
include("evolution/orbital_evolution.jl")
include("evolution/Trajectory.jl")
include("evolution/generated.jl")

# Use a Trajectory (including its Scheme) to generate a waveform (which is defined from the
# references and pn_expressions; no new formulas or variables should be defined here).
include("waveforms/mode_weights.jl")
include("waveforms/sampling.jl")
include("waveforms/coorbital.jl")
include("waveforms/inertial.jl")
include("waveforms/Waveform.jl")

# The compatibility layer for code written against GWFrames.
include("GWFrames.jl")

# The precompile workload, which uses everything above.
include("precompilation.jl")

end
