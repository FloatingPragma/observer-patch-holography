# Calibration from closed currents

[Result and commands](README.md) · [Timing proof](ALIASES.md)

## Authority and inputs

At [OpenWave 97a9d53d](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion),
the OW-23 test is “coupling varies with scale (onset at the core radius)”.
The [maintainer ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
permits a different mechanism. The comparison must distinguish the scale
of an apparatus from that of the measured interaction. The official M10
pin is Interval Echo at 09f062f7 and the open M10/OPH search was empty.

The reference for this test is Reciprocal Seam at `028fedd197e4db1a2900cb27495c66bc399c5784`.
The [frequency catalogue](../../../particles/observer_census/free_modes/README.md)
establishes the available sharp transfers. The [one-line loss relation](../../row_23/noise_control/PROOF.md)
and [clock instructions](../../../CLOCKS.md) extend the
[visibility calibration](../visibility_calibration/README.md).
The [observer register](../../../../../../docs/registers/OBSERVABLES.json)
and [clock gauge](../../../../../../Lean/Time/ClockReadout.lean)
separate a calibrated interval from an independent elapsed time.
This experiment tests identification of local sampling intervals
and action gain, using the supplied free-step schedule.
The [prior design](DESIGN.md) identifies the known results.
The timing spacings, thresholds, relay and noise are experimental choices.
The calendar, ground, lift, closure of the aperture, balanced coherent
controller and erasure of route records are hypotheses. A retained path
record kills the fringe. Conditioning on prepared sharp charges incurs
no inferred frequency of occurrence from the selected shot.

## Preparation

Let C be the signed seams by faces for the chart in [records.json](records.json),
ordered by smaller owner first. Take z to be the indicator of face 2,
or the signed indicators of faces 3, 5, 8 and 13 with signs +, −, −, +.
The two circuits deposit J = 3Cz at fixed magnetic reading, with
CᵀCz = λz and S = ‖Cz‖² equal to 6 and 28. The other charges cancel.

The [compiler](acquire.py) temporarily brings two identified stocks to
adjacent rim positions by exchange paths. An endpoint transposition
walks a path and retraces it except for the last edge. Exchange the
adjacent stocks directly and transpose them back around the rest of the
rim. Undo the temporary paths. Each spectator returns with no net
current from its charge. The lists use 16 and 114 calls per write.
The [kernel replay](relay.mjs) uses the actual Collider WebAssembly
kernel and electric comparison on the two lists, checks all 49 sharp
swap columns, compares the resulting signed currents and returns all
stocks to their initial labels. The reverse lists subtract the same
current after a free wait. The proof by tracking every stock separately
in [check.py](check.py) is independent of the compiler and kernel.
The aperture uses unit area on each of its 27 hexagons and omits
exterior faces under its declared closure.

## Two waits

For w = h² let x = cos φ = 1−λw/2. The [rotation identity](../../row_04/quantum_flight/PROOF.md)
gives sin φ = hν and ν² = λ(1−λw/4). A closed write displaces
one oscillator direction by α with ‖α‖² = 9 S/(2κν).
Recombination after n updates leaves (exp(−inφ)−1)α.
The absolute interference amplitude V and the negative log loss D obey

    Vₙ = exp(−Dₙ),
    Dₙ = (1+2m) g S (1−cos(nφ))/(2 sin φ),   g = 9h/κ.
    R = D₂ₙ/Dₙ = 2+2Tₙ(x),                  D₃ₙ = Dₙ (R−1)².

Here m = 0 for the declared c5 reference or the mean squared amplitude
of added circular Gaussian noise, 1/8 for Isolated and 1/4 for Connected.
The factor is independent of the wait within a scan. A displacement
shared by both arms contributes only a phase, which cancels in V.
The supplied c4 oscillator law uses κ = 18 for acquisition, absent from
the inversion. Computing the loss by real oscillator updates and using
54-digit arithmetic in the scalar formula agree within 3 × 10⁻¹³ for
every stored fringe, including h = 2/5. The [changed-law calculation](controls.py)
varies the step in the same update and uses its corresponding stationary
ground. The claim does not distinguish a change of frequency produced
by another source with identical records.

The [reader](read.py) widens both visibilities by 3 × 10⁻¹³.
It widens the logs by 10⁻³⁹ at 42 digits and rounds the loss ratio
outward to a grid of 10⁻¹⁰. For each integer n and each endpoint
it brackets the roots of R = 2+2Tₙ(1−λw/2). Trigonometry proposes
centres only. Rational endpoint checks prove a strict sign change
in n separate brackets of this degree-n polynomial. Since both
ratio endpoints lie strictly between 0 and 4, adjacent pairs of
roots delimit all possible branches. Intersect the brackets extended
over each allowed branch for the two measured lines at 0 < w < 4/9.
The data permit one pair. The reported simple fraction is a representative
inside the surviving interval. The finite precision result is the interval.

## Phase and electric controls

Either prepare one additional copy of the same closed current or
skip it, before the two-arm experiment. For writer bit b, set
f = exp(−inφ)α. Compare |bf⟩ to D(−α)|(b+1)f⟩ at readout, where
D denotes a displacement. The Weyl phase of the inverse write is
Im⟨(b+1)f,−α⟩. The overlap phase adds Im⟨bf,(b+1)f−α⟩.
A common incident displacement rotates both results equally. We use
a compensated phase reference on matched copies. The three blank
probabilities at 0 and ±π/2 give Z = 2p₀−1 + i(p₋−p₊), with the
other port receiving the complementary probability. Thus

    −arg(Z₁/Z₀) = g S sin(nφ)/sin φ   modulo 2π.

This tests the [prescribed-current phase](../../row_23/released_kernel/PROOF.md)
with a complete closed circuit. At n = 1, the measured loss implies
0 < gS ≤ 2D₁/tan(φ/2) for m ≥ 0, resolving the allowed turn in each
of the four scans. Only the first vacuum Isolated angle sets g. An
extra phase dependent on the writer would bias this inference. The
calculation imports the coherent control and computes the output law.
The kernel directly tests its sharp exchange lists and electric steps.

For a signed pulse E₀ and zero initial magnetic difference,

    E₁ = (I−wCCᵀ)E₀,     Eₙ₊₁ = (2I−wCCᵀ)Eₙ − Eₙ₋₁.

[check.py](check.py) multiplies the recurrence by 9ⁿ for exact integer
comparisons at w = 1/9, independently of both acquisition codes.
For uncertainty from the measured w, each eigenvalue of CCᵀ is at
most 12 by the absolute row sums of CᵀC. Each nonzero line propagates
as cos((2n+1)u)/cos u with 2u = arccos x. Its x derivative is bounded
by ((2n+1)²+2)/2 using |sin(ku)| ≤ k|sin u| and cos u ≥ 1/√2
throughout the retained interval. The static component is unchanged.
The relay pulse norm is 6. Multiplying by 6 for λ/2 and by
1.7 × 10⁻¹¹ for the w uncertainty preserves both threshold decisions
on the entire 60-record relay trace. The earlier exact zeros through
count 7 also follow from support. A changed seam can affect only
other seams on the same face during one update. The connected part
of the relay starts on seam 11 and needs eight such moves to reach 32.
The sensitivity statements concern the computed probabilities and
specified calibration errors. A laboratory instrument would also
need control of preparation, coherence, repeated sampling and timing.
