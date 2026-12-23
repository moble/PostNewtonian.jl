module PostNewtonian

using ForwardDiff: ForwardDiff
using LinearAlgebra: LinearAlgebra, ×, ⋅
using Quaternionic: AbstractQuaternion, Quaternion, QuatVec, Rotor, components
using Random: Random, AbstractRNG, Xoshiro
using StaticArrays: StaticArrays, FieldVector, SArray, Size
# A test item may be given in the source, as one does beside each state.
using TestItems: @testitem

# Numbers and series; nothing here refers to a binary.
include("arithmetic/numbers.jl")
public numbertype, primal

include("arithmetic/PNBase.jl")
public PNBase

include("arithmetic/math_constants.jl")
public γₑ, ζ

include("arithmetic/PNTerm.jl")
public PNTerm

include("arithmetic/truncated_series.jl")
public NoTerm

include("arithmetic/PNExpansion.jl")
public PNExpansion

# The objects that the rest of the package passes around; nothing here is physics.
include("core/errors.jl")
public MissingVariable, MissingApproximation, IncompatibleBinary

include("core/Binary.jl")
export Binary
public BinaryState, BinaryParameters, NoParameters, map_numbers

include("core/binary_traits.jl")
public isnonspinning,
    isspinaligned,
    isnoneccentric,
    isbound,
    isquasicircular,
    isquasispherical,
    iseccentric,
    iseccentricnonprecessing
public spin_trait, orbit_trait, body_trait, isbinaryblackhole
public GenericSpins, AlignedSpins, NoSpins, AnyOrbit, Bound, NoneccentricOrbit

include("core/Approximation.jl")
export PNApproximation
public Approximation,
    Harmonic,
    ADM,
    ConservedNormCovariant,
    CanonicalNewtonWigner,
    KeepIncomplete,
    TruncateIncomplete
public isharmonic, isadm, isconservednormcovariant, iscanonicalnewtonwigner
public order, order_name, @order_name, orders, coordinates, spin_variables, approximation
public incomplete, replacements, atorder
public Coordinates, SpinVariables, IncompleteOrders

include("core/ascii_names.jl")
public ascii_name, unicode_name, @ascii_keywords

include("core/dimensions.jl")
public Dimension, 𝐌, 𝐋, 𝐓, 𝐀, Dimensionless, exponents, mass_dimension

# The language in which a formula is written; formulas are not actually written here.
include("formulas/quantity_types.jl")
public Quantity, Variable, PNExpansionVariable, PNExpression
public expansion, terms, c⁻¹exponent, complete_order, vocabulary, dimension
public stored_quantities, stored_rates

include("formulas/definitions.jl")
public @variable, @pn_expression, @pn_expansion, @decimals

include("formulas/modules.jl")
public @formulas

include("formulas/check_reference.jl")
public check_reference

include("formulas/derivatives.jl")
public Derivative, rate

# The shared vocabulary.  These are general definitions; state types don't get used yet.
include("variables/PNVariables.jl")
# Every name is public, in both of its spellings, but isn't exported, because a user may
# want the same names for their own variables.
using .PNVariables: c, G
using .PNVariables: M₁, M1, M₂, M2, M, total_mass, μ, reduced_mass, ν, reduced_mass_ratio
using .PNVariables: δ, mass_difference_ratio, ℳ, chirp_mass
public c, G, M₁, M1, M₂, M2, M, total_mass, μ, reduced_mass, ν, reduced_mass_ratio
public δ, mass_difference_ratio, ℳ, chirp_mass
using .PNVariables: v, x, Φ, Phi, Ω, Omega, R, n̂, n_hat, λ̂, lambda_hat, ℓ̂, ell_hat
using .PNVariables: Rʷ, R_w, Rˣ, R_x, Rʸ, R_y, Rᶻ, R_z
using .PNVariables: γₚₙ, inverse_separation, r, separation, r₀′, r0prime
using .PNVariables: L⃗_N, L_N
public v, x, Φ, Phi, Ω, Omega, R, n̂, n_hat, λ̂, lambda_hat, ℓ̂, ell_hat
public Rʷ, R_w, Rˣ, R_x, Rʸ, R_y, Rᶻ, R_z
public γₚₙ, inverse_separation, r, separation, r₀′, r0prime
public L⃗_N, L_N
using .PNVariables: χ⃗₁, chi1, χ⃗₂, chi2, χ₁ˡ, chi1_ell, χ₂ˡ, chi2_ell
using .PNVariables: χ₁ˣ, chi1_x, χ₁ʸ, chi1_y, χ₁ᶻ, chi1_z
using .PNVariables: χ₂ˣ, chi2_x, χ₂ʸ, chi2_y, χ₂ᶻ, chi2_z
using .PNVariables: χ₁, chi1_magnitude, χ₂, chi2_magnitude
using .PNVariables: χ⃗₁², chi1_squared, χ⃗₂², chi2_squared
using .PNVariables: χₑ, chi_eff, χₚ, chi_p
using .PNVariables: S⃗₁, S1, S⃗₂, S2, S⃗, total_spin, Σ⃗, Sigma
public χ⃗₁, chi1, χ⃗₂, chi2, χ₁ˡ, chi1_ell, χ₂ˡ, chi2_ell
public χ₁ˣ, chi1_x, χ₁ʸ, chi1_y, χ₁ᶻ, chi1_z
public χ₂ˣ, chi2_x, χ₂ʸ, chi2_y, χ₂ᶻ, chi2_z
public χ₁, chi1_magnitude, χ₂, chi2_magnitude
public χ⃗₁², chi1_squared, χ⃗₂², chi2_squared
public χₑ, chi_eff, χₚ, chi_p
public S⃗₁, S1, S⃗₂, S2, S⃗, total_spin, Σ⃗, Sigma
using .PNVariables: Λ₁, Lambda1, Λ₂, Lambda2, κ₁, kappa1, κ₂, kappa2
using .PNVariables: λ₁, lambda1, λ₂, lambda2, Λ̃, Lambda_tilde
public Λ₁, Lambda1, Λ₂, Lambda2, κ₁, kappa1, κ₂, kappa2, λ₁, lambda1, λ₂, lambda2
public Λ̃, Lambda_tilde

# The kinds of binary.  Only a state's own file refers to its fields; enough `Variable`
# methods should be defined here that everything necessary will be available through them.
# The relations come first, so that each state's file adds its own methods of them.
include("binaries/relations.jl")
public aligned, swapped, with, solved

include("binaries/Quasicircular.jl")
export Quasicircular

include("binaries/Quasispherical.jl")
public Quasispherical

include("binaries/bodies.jl")
export BBH
public BlackHole, NeutronStar, Bodies, BHNS, NSNS

include("binaries/validity.jl")
public validity

include("binaries/check_state.jl")
public required_variables, check_state

include("binaries/construction.jl")
include("binaries/examples.jl")
public superkick, hangup_kick, LVKPrior

# One file for each source, included in order of publication (by year, and within a year
# by arXiv identifier), so that a page may import from earlier ones, as a paper relies on
# earlier papers.
include("references/Kidder1995.jl")
include("references/Alvi2001.jl")
include("references/SasakiTagoshi2003.jl")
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
using .PNExpressions: ℰ, binding_energy, ℰ′, binding_energy_deriv, ℱ, gw_energy_flux
public ℰ, binding_energy, ℰ′, binding_energy_deriv, ℱ, gw_energy_flux
using .PNExpressions: γₚₙ′, inverse_separation_deriv, r′, separation_deriv
public γₚₙ′, inverse_separation_deriv, r′, separation_deriv
using .PNExpressions: Ω⃗ᵪ₁, Omega_chi1, Ω⃗ᵪ₂, Omega_chi2
public Ω⃗ᵪ₁, Omega_chi1, Ω⃗ᵪ₂, Omega_chi2
using .PNExpressions: Ω⃗ₚ, Omega_p
public Ω⃗ₚ, Omega_p
using .PNExpressions: Ṁ₁, M1_dot, Ṁ₂, M2_dot, Ṡ₁, S1_dot, Ṡ₂, S2_dot
public Ṁ₁, M1_dot, Ṁ₂, M2_dot, Ṡ₁, S1_dot, Ṡ₂, S2_dot
using .PNExpressions: χ⃗̇ₐ₁, chi1_dot_absorbed, χ⃗̇ₐ₂, chi2_dot_absorbed
public χ⃗̇ₐ₁, chi1_dot_absorbed, χ⃗̇ₐ₂, chi2_dot_absorbed
using .PNExpressions: h, Ψ_M
public h, Ψ_M
using .PNExpressions: Ω_ISCO, Omega_ISCO
public Ω_ISCO, Omega_ISCO
using .PNExpressions: τ, estimated_time_to_merger
public τ, estimated_time_to_merger
using .PNExpressions: Ω_ud₊, Omega_ud_plus, Ω_ud₋, Omega_ud_minus
public Ω_ud₊, Omega_ud_plus, Ω_ud₋, Omega_ud_minus
using .PNExpressions: isupdown
public isupdown

# Schemes for evolving a binary.  From here on, formulas are written only from the
# expressions included above, as the rates of a scheme are in its formula module.
include("schemes/Scheme.jl")
public Scheme, tangent, termination, scheme, check_scheme

# The rates of change of `v` come before the TaylorT schemes, whose tangents use them.
include("schemes/TaylorT/rates.jl")
using .TaylorTRates: v̇ₜ₁, TaylorT1_v_dot, v̇ₜ₄, TaylorT4_v_dot, v̇ₜ₅, TaylorT5_v_dot
public v̇ₜ₁, TaylorT1_v_dot, v̇ₜ₄, TaylorT4_v_dot, v̇ₜ₅, TaylorT5_v_dot

include("schemes/TaylorT/TaylorT.jl")
export TaylorT1
public TaylorT, TaylorT4, TaylorT5, v̇ₜ

include("schemes/TaylorT/termination.jl")

# Higher-level interfaces that just call out to the relevant scheme.  The solver's packages
# are named here first.
using OrdinaryDiffEqVerner: Vern9
using SciMLBase: SciMLBase, CallbackSet, ContinuousCallback, DiscreteCallback, ODEProblem
using SciMLBase: get_du, init, solve!, terminate!

include("evolution/defaults.jl")
include("evolution/problem.jl")
include("evolution/termination.jl")
include("evolution/Trajectory.jl")
public Trajectory, Solved, Sampled, times, states, terminated_by

include("evolution/orbital_evolution.jl")
export orbital_evolution

include("evolution/generated.jl")

# Use a Trajectory (including its Scheme) to generate a waveform (which is defined from the
# references and pn_expressions; no new formulas or variables should be defined here).
include("waveforms/mode_weights.jl")
public mode_weights!, h!, Ψ_M!, spin_weight

include("waveforms/sampling.jl")
public uniform_in_phase

# The container comes before the functions that return it.
include("waveforms/Waveform.jl")
public Waveform, trajectory

include("waveforms/coorbital.jl")
export coorbital_waveform

include("waveforms/inertial.jl")
export inertial_waveform

# The compatibility layer for code written against GWFrames.
include("GWFrames.jl")

# The precompile workload, which uses everything above.
include("precompilation.jl")

end
