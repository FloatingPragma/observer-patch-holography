# Could two spatial phases correct the area survey?

**The Level 4 guide resolves one and two cells.** A conditional calculation
then recovers two length changes on the Level 202 marker layout. It fails
when both the physical cell length and the sweep duration vary together
with the metric. A transfer of the laboratory ruler between these
experiments remains open.

[Computation](phase_area.py) · [Inputs and outputs](phase_area.json) ·
[Proof of the pitch counts](phase_rank.md) · [Checks](test_phase_area.py)

## 2a · First check the receiver

Use the [four named holders and recorded phase settings](../row_27/phase_flight.md)
at Level 4, release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Home 4874 compares marks at 4926,4925 and 4901, with five matched
continuing writes per sweep. The same impulse gives all settings.
The unwrapped round-trip phase S at k=.1,.4,1.25,2.2,2.9 returns
one and two cells respectively under the five-column inversion.
The reserved k=1.8 gives 3.6 and 7.2 radians. This is a blank test.
Its real frequency interpretation uses the homogeneous continuation.
The temporal angle of the discounted detector differs from ω.
Under a changing field the transfer to a real-frequency phase derivative
must be established independently.

## 2b · What to predict on two other chords

On a uniform calibrated blank assume stationary propagation phase on the
same ray for each pitch. At fixed incident frequency the [linearized
equation](phase_rank.md) gives the following row for the slope of S/2.

    [k, −ω/v, −1/v, −1/(v sin ω), −(1−cos k)/(v sin ω)] · (δL,N,U,D,P)

The columns represent length in cells, clock-rate change, additive
frequency shift, gap change and transfer change. The last four
coefficients in the vector are path integrals. If cell length and
proper sweep duration are stable, the independent optical increment
R=δL−N eliminates N. Use k=.1,.4,2.2,2.9 in that case. Keep 1.8
for a control. With unit blank lengths convert to a proper squared
length slope 2δL. The two paths 12 and 23 suffice for the [echo
calculation](radar_clock.md) on the proposed 1235 layout.

For the nominal dispersive law the length error gains on half-phase
slopes are below 5.06 and 1.46 respectively. Including the 22 directed
echo slopes, uniform errors ε on squared echoes and η on half-phase
slopes contribute at most 834ε+2891η to the leading area in the
five-pitch test and 873ε+834η with four. These are unit-step
sensitivities. Allow separately for path matching, local calibration,
phase unwrapping, drift, the short-wavelength approximation and all
remainders. Closely spaced pitches need their own bounds.

## Synthetic controls, with no measured area assigned

The following tests use the [1235 marker positions](survey_rank.md),
Level 202 r13952, same release, seed 2026120202, shot zero, manifest
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Supply the optical and proper fields. Along each chord vary the local
offset, gap and transfer with slopes (.003,.0004,−.002) times 6x(1−x)
for x from zero to one. Solve the local dispersion before integration.
Take a five-point forward derivative with step .00003, permitting a
one-sided gap change. The two inversions reproduce area slopes 0,
−2.513274, 95.224297 and 1.044863 to within .00001 in the moving,
de Sitter, hidden and anisotropic controls.

* An extra duration slope .02 times that profile leaves five pitches
  accurate but the four-pitch prediction misses the reserved phase slope
  by over .001. A frequency-specific offset .01 at the reserved pitch
  defeats both predictions by over .018.
* Rescale the cell and sweep by the same hidden lapse factor. Both
  inversions then give zero within .00001 while the proper area slope is
  95.224297. All phase controls agree. The [exact invariance](phase_rank.md#2b--the-proper-length-ambiguity)
  explains why adding pitches does not resolve this example.

The [actual first turns](../row_27/turn_phase.md) on 1235 respond to
the source and to independent controls. They have no calibrated spatial
pitch. A [separate clock comparison](tip_gradient.md) could decide
the missing slope without interpreting these turns as light.
