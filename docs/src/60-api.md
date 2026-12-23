# [API Reference](@id api)

This page lists every documented name of the package in the order of the source: each part
of `src/` in the order in which the main file includes it, and each file of a part in turn.
A part uses only the parts before it, so the page can be read from the top.

```@index
Pages = ["60-api.md"]
```

## The arithmetic

These are the numbers and the series of a formula.  Nothing here refers to a binary.

### Number types

```@autodocs
Modules = [PostNewtonian]
Pages = ["arithmetic/numbers.jl"]
```

### Exact numbers

```@autodocs
Modules = [PostNewtonian, PostNewtonian.PNBase]
Pages = ["arithmetic/PNBase.jl"]
```

### Constants

```@autodocs
Modules = [PostNewtonian]
Pages = ["arithmetic/math_constants.jl"]
```

### One term of a series

```@autodocs
Modules = [PostNewtonian]
Pages = ["arithmetic/PNTerm.jl"]
```

### The coefficients of series

```@autodocs
Modules = [PostNewtonian]
Pages = ["arithmetic/truncated_series.jl"]
```

### Truncated series

```@autodocs
Modules = [PostNewtonian]
Pages = ["arithmetic/PNExpansion.jl"]
```

## The objects

These are the objects that the rest of the package passes around.  Nothing here is physics.

### Exceptions

```@autodocs
Modules = [PostNewtonian]
Pages = ["core/errors.jl"]
```

### The binary

```@autodocs
Modules = [PostNewtonian]
Pages = ["core/Binary.jl"]
```

### The traits of a binary

```@autodocs
Modules = [PostNewtonian]
Pages = ["core/binary_traits.jl"]
```

### The approximation

```@autodocs
Modules = [PostNewtonian]
Pages = ["core/Approximation.jl"]
```

### ASCII names

```@autodocs
Modules = [PostNewtonian]
Pages = ["core/ascii_names.jl"]
```

### Dimensions

```@autodocs
Modules = [PostNewtonian]
Pages = ["core/dimensions.jl"]
```

## The language of a formula

### Quantities

```@autodocs
Modules = [PostNewtonian]
Pages = ["formulas/quantity_types.jl"]
```

### Definitions

```@autodocs
Modules = [PostNewtonian]
Pages = ["formulas/definitions.jl"]
```

### Formula modules

```@autodocs
Modules = [PostNewtonian]
Pages = ["formulas/modules.jl"]
```

### The contract of a formula module

```@autodocs
Modules = [PostNewtonian]
Pages = ["formulas/check_reference.jl"]
```

### Derivatives

```@autodocs
Modules = [PostNewtonian]
Pages = ["formulas/derivatives.jl"]
```

## The shared vocabulary

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/PNVariables.jl"]
```

### Physical constants

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/physical_constants.jl"]
```

### Masses

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/masses.jl"]
```

### The orbit and the frame

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/orbit.jl"]
```

### Spins

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/spins.jl"]
```

### Notation that papers share

These names are neither public nor brought into `PostNewtonian`, so a
paper imports them from `PostNewtonian.PNVariables` under its own
spelling.

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/shared_notation.jl"]
```

### Parameters of the bodies

```@autodocs
Modules = [PostNewtonian.PNVariables]
Pages = ["variables/finite_size.jl"]
```

## The kinds of binary

### Relations between binaries

```@autodocs
Modules = [PostNewtonian]
Pages = ["binaries/relations.jl"]
```

### Quasicircular orbits with aligned spins

```@autodocs
Modules = [PostNewtonian, PostNewtonian.QuasicircularVariables]
Pages = ["binaries/Quasicircular.jl"]
```

### Noneccentric orbits with precessing spins

```@autodocs
Modules = [PostNewtonian, PostNewtonian.QuasisphericalVariables]
Pages = ["binaries/Quasispherical.jl"]
```

### The bodies

```@autodocs
Modules = [PostNewtonian, PostNewtonian.BodyVariables]
Pages = ["binaries/bodies.jl"]
```

### The validity of a binary

```@autodocs
Modules = [PostNewtonian]
Pages = ["binaries/validity.jl"]
```

### The contract of a state type

```@autodocs
Modules = [PostNewtonian]
Pages = ["binaries/check_state.jl"]
```

### A binary from keywords

```@autodocs
Modules = [PostNewtonian]
Pages = ["binaries/construction.jl"]
```

### Example binaries

```@autodocs
Modules = [PostNewtonian]
Pages = ["binaries/examples.jl"]
```

## The package's expressions

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/PNExpressions.jl"]
```

### Defaults and the everyday approximation

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/choices.jl"]
```

### The binding energy

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/binding_energy.jl"]
```

### The energy flux

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/flux.jl"]
```

### The absorption at the horizons

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/absorption.jl"]
```

### The precession

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/precession.jl"]
```

### The separation

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/separation.jl"]
```

### The modes of the strain

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/modes.jl"]
```

### The modes of the supermomentum

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/supermomentum.jl"]
```

### Estimates of the merger

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/merger_estimates.jl"]
```

### The up–down instability

```@autodocs
Modules = [PostNewtonian.PNExpressions]
Pages = ["pn_expressions/up_down_instability.jl"]
```

## Schemes

```@autodocs
Modules = [PostNewtonian]
Pages = ["schemes/Scheme.jl"]
```

### The rates of the TaylorT schemes

```@autodocs
Modules = [PostNewtonian, PostNewtonian.TaylorTRates]
Pages = ["schemes/TaylorT/rates.jl"]
```

### The TaylorT schemes

```@autodocs
Modules = [PostNewtonian]
Pages = [
    "schemes/TaylorT/TaylorT.jl",
    "schemes/TaylorT/termination.jl",
]
```

## The evolution

### The problem for the solver

```@autodocs
Modules = [PostNewtonian]
Pages = ["evolution/problem.jl"]
```

### Trajectories and evolutions

```@autodocs
Modules = [PostNewtonian]
Pages = ["evolution/Trajectory.jl", "evolution/orbital_evolution.jl"]
```

## Waveforms

```@autodocs
Modules = [PostNewtonian]
Pages = [
    "waveforms/mode_weights.jl",
    "waveforms/sampling.jl",
    "waveforms/Waveform.jl",
    "waveforms/coorbital.jl",
    "waveforms/inertial.jl",
]
```
