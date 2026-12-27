@testitem "A waveform keeps the modes of one time adjacent" setup = [ShortEvolutions] begin
    # A waveform stores the modes of one family at chosen times in a matrix with a column
    # for each time, so that the modes of one time are adjacent in memory, in the order of
    # `mode_weights!`, with the trajectory of the binary at those times as a set of steps.
    # This item checks that layout on the co-orbital waveform of a short evolution: the
    # size and the strides of the matrix, each column against `h!` at that step, and
    # `waveform[ℓ, m]` against its row, all exactly.  It also checks that `times`,
    # `trajectory`, `scheme`, `approximation`, and `numbertype` of the waveform are those
    # of its trajectory, that a quantity on the waveform is the quantity on its trajectory,
    # that the waveform stores the family `h`, the range of `ℓ`, and the frame, and that
    # its spin weight is that of `h`, −2.  A failure means that a mode would be read from
    # the wrong place, or that a waveform would be paired with the wrong times.
    using PostNewtonian: Sampled, h, h!, numbertype, scheme, approximation, times
    using PostNewtonian: trajectory, spin_weight, Ω, v, Trajectory

    evolution = short_evolution()
    waveform = coorbital_waveform(evolution; ℓₘₐₓ=4)
    steps = trajectory(waveform)
    n = length(evolution)
    @test steps isa Trajectory{<:Sampled}
    @test collect(steps) == collect(evolution)
    @test times(waveform) == times(evolution)
    @test scheme(waveform) === scheme(evolution)
    @test approximation(waveform) === approximation(evolution)
    @test numbertype(waveform) === Float64
    @test Ω(waveform) == Ω(evolution)
    @test v(waveform) == v(steps)
    @test (waveform.family, spin_weight(waveform)) === (h, -2)
    @test (waveform.ℓₘᵢₙ, waveform.ℓₘₐₓ, waveform.frame) === (2, 4, :coorbital)

    modes = waveform.modes
    @test size(modes) == (21, n)
    @test strides(modes) == (1, 21)
    a = approximation(evolution)
    for j ∈ 1:n
        @test modes[:, j] == h!(zeros(ComplexF64, 21), evolution[j], a; ℓₘₐₓ=4)
    end
    order = [(ℓ, m) for ℓ ∈ 2:4 for m ∈ (-ℓ):ℓ]
    for (row, (ℓ, m)) ∈ enumerate(order)
        @test waveform[ℓ, m] == modes[row, :]
    end
end

@testitem "A mode outside a waveform's range is refused" setup = [ShortEvolutions] begin
    # A waveform stores the modes `(ℓ, m)` with `|m| ≤ ℓ` from `ℓₘᵢₙ` through `ℓₘₐₓ`, and
    # `waveform[ℓ, m]` raises an `ArgumentError` for any other mode.  Its constructor
    # raises one when the matrix of modes does not have a row for each mode and a column
    # for each step of the trajectory, and when the frame is not `:coorbital`, the one
    # frame that is written so far.  This item checks each error and the values in its
    # message.  A failure means that a mode that was not computed could be read, or that a
    # waveform could be made with modes that do not match its trajectory or in a frame that
    # does not exist.
    using PostNewtonian: h, trajectory, Waveform

    waveform = coorbital_waveform(short_evolution(); ℓₘᵢₙ=3, ℓₘₐₓ=4)
    for (ℓ, m) ∈ ((2, 2), (5, 0), (3, 4), (4, -5))
        @test_throws ArgumentError waveform[ℓ, m]
        @test_throws "Got `(ℓ, m) = ($ℓ, $m)`" waveform[ℓ, m]
    end

    steps = trajectory(waveform)
    n = length(steps)
    @test Waveform(steps, zeros(ComplexF64, 16, n), h, 3, 4, :coorbital) isa Waveform
    for shape ∈ ((15, n), (25, n), (16, n - 1))
        modes = zeros(ComplexF64, shape...)
        @test_throws ArgumentError Waveform(steps, modes, h, 3, 4, :coorbital)
        @test_throws "Got `size(modes) = $shape`" Waveform(
            steps, modes, h, 3, 4, :coorbital
        )
    end
    modes = zeros(ComplexF64, 16, n)
    @test_throws ArgumentError Waveform(steps, modes, h, 3, 4, :inertial)
    @test_throws "Got `frame = :inertial`." Waveform(steps, modes, h, 3, 4, :inertial)
end
