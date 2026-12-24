```@meta
CurrentModule = PostNewtonian
```

# Computing a waveform

[`coorbital_waveform`](@ref) computes the modes of the gravitational
waves along a trajectory, which [`orbital_evolution`](@ref) returns.
Here is a binary with spins along the orbital axis, evolved from
`v = 0.2` to the orbital frequency `Ω = 0.05`, and its waveform:

```jldoctest waveforms
julia> using PostNewtonian

julia> binary = BBH(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.2);

julia> scheme = TaylorT1(PNApproximation(7//2));

julia> trajectory = orbital_evolution(binary, scheme; Ωₗ=0.05);

julia> waveform = coorbital_waveform(trajectory);
```

`waveform[ℓ, m]` is the mode `(ℓ, m)` of the strain, a vector with a
complex number for each step of the trajectory:

```jldoctest waveforms
julia> length(waveform[2, 2]) == length(trajectory)
true

julia> abs(waveform[2, 2][end]) > abs(waveform[2, 2][1])
true
```

The modes are those of the strain times the distance to the source, so
they have the dimension of a length, as described on the page
[Units](@ref).  They run from `ℓ = 2` through `ℓ = 8`, unless the
keywords `ℓₘᵢₙ` and `ℓₘₐₓ` give another range.

The *co-orbital frame* turns with the binary.  With spins along the
orbital axis, as here, its modes change only as fast as `v` does.
With other spins, they also change as the frame turns relative to the
spins.  In both cases, the steps of the trajectory are enough to
follow them.  Other times are given with the keyword `times`, and the
trajectory is then interpolated:

```jldoctest waveforms
julia> using PostNewtonian: times

julia> chosen = range(0, times(trajectory)[end]; length=1000);

julia> waveform = coorbital_waveform(trajectory; times=chosen);

julia> length(waveform[2, 2])
1000
```

A quantity that is called on a waveform gives its value at each of the
times:

```jldoctest waveforms
julia> using PostNewtonian: Ω

julia> Ω(waveform)[end] ≈ 0.05
true
```

The modes in the inertial frame, which [`inertial_waveform`](@ref) is
meant to compute, aren't written yet.
