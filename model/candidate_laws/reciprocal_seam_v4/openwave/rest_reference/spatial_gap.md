# How much of a rest reading can a spatial pattern predict?

**The spatial test predicts the temporal splitting on 36 uniform settings across nine guides.**
The same test rejects all 72 changes of the electric pattern. Two uniform
field strengths give attenuation lengths near 28.28 and 9.43 cells on
the repeated guide. They are settings of the same lower. A common energy
per lower cancels. These lengths therefore provide an independent check
of a difference equation and leave the absolute rest assignment open.

[Reconstruction](spatial_gap.py) · [Nine source and detector records](spatial_inputs.json) ·
[Raw rates and comparisons](spatial_gap.json) · [Independent checks](test_spatial_gap.py)

## 1 · Archive and follow-up

Use Level 202 r13952, release `20261203-electric-seams-v1`, campaign
`20261213-v4-r13952-01`, seed 2026120202, shot 0. The mounted manifest
has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The extract comes from the Collider `return-sources.json` with SHA-256
`aa7c06474db62d280877a5aaf43ad75ffc2694228290f2b88f2907a71526094c`.
The source check compared every path key, reciprocal slot and priority
with the mounted arrays. The code checks the electric balance at each
placement. Nine enrolled paths cover all six source groups. They give
twelve distinct active settings repeated on different wiring.

Start a new trial **after** the source handoff. Keep the joint outcome
with upper at H, vacancy at A and lower at B for preparing that handoff.
The comparison below is per prepared copy. It gives no probability of
that capture. On the last eight holders of each path prepare one lower
among vacancies with coherent electric writes and the specified parked
exterior. In group 2 entry 1235 the two receiving pairs in seat order
are (1370901768,1370899716) and (1370899719,1370899718). The extract
gives seats 2 through 5 for every path. Each holder counts two continuing
local records from release, including waits. Even bonds precede odd ones.
The archive supplies the wiring. The field choices, waves, reference and
projectors are supplied for these simulated comparisons.

## 2a · Recover the trace from eight probabilities

Let j=0,1,2,3 label consecutive cells of two holders. Use amplitudes
proportional to (−1)ʲ exp(−s j) times the same normalized two-site ray
in every cell. Keep the sign and normalization across cells. First use
s=.16 and .32 on separate copies. Neither input is a stationary mode.
At one sweep the two middle cells are unaffected by end reflections.
Call the transfer to cell j divided by its launch amplitude T(s).
The launch weight there is wⱼ.

* For both signs along each of the three Pauli axes, count the probability
  of returning to that ray **in this cell**. Sum the six rates to get H.
* For the two site inputs also sum the chances of either output in the
  cell, giving B. Count all other outcomes as misses in every comparison.

Expansion in the identity and Pauli matrices gives
H/wⱼ = tr(T†T)+|tr T|² and B/wⱼ = tr(T†T). Thus
\(z(s)=\sqrt{(H-B)/(4w_j)}=|\operatorname{tr}T|/2\).
This holds for nonunitary local transfer too. The whole guide evolves
unitarily. No observer reads a wave amplitude or an absolute phase.

The [two-contact action](../row_02/three_cells.md) fixes the form of
the transfer on the repeating field f,−3−f. Substitute −exp(−s) for
the intercell factor in the two local gates. After removing a common
phase the determinant is one and on the short positive branch

    z(s) = c₀ + p (cosh s − 1).
    cos ω(k) = c₀ − p (1−cos k).

Solve for c₀,p at **only the first receiver**. Reserve that receiver at
s=−.24, .18i and 0 and the other receiver at all five settings. The
imaginary input is an ordinary real spatial phase. Require all eight
predictions to hold before interpreting any length. For each of the two
changed settings (four-link and six-link repeats) a reserved trace misses
by more than .0012 after the error allowance. The test rejects this
two-link calibration on them. It does not rule out longer-period modes.

A [phase control](test_spatial_control.py) flips only the last cell's
launch sign. Initial populations and the first receiver agree with the
original throughout all 36 uniform settings. The second receiver misses
the predicted zero-tilt trace by over .4996. An unread random sign
still misses by over .2091. Erasing the analyser's own phase reference
also spoils recovery. The input and detector require coherence.

## 2a · Check the stationary branch without its time beat as input

At zero frequency relative to the two branches' midpoint, det(T−I)=0
after that phase removal. The positive spatial exponent and independent
temporal prediction are therefore

    κ = acosh(1+(1−c₀)/p),       δ = acos c₀,
    μ = 2√p sinh(κ/2) = 2 sin(δ/2),     I = sin δ / p.

The last quantity follows by twice differentiating ω at zero pitch.
It is inverse curvature in sweep and cell units. The [finite check](test_spatial_gap.py)
finds a common input spinor returning up to phase in both middle cells
at ±κ. Its residual is below 10⁻¹¹. At 0 and 2κ even the smallest
residual exceeds .005. This checks a local spatial solution. The
infinite length 1/κ is extrapolated by repeating that same cell rule.
No observer has watched a signal decay over 28 cells of a four-cell path.

Compare 2δ to a separate four-port temporal measurement on the same
guide. With ports a,b,c,d take |atan2(c−d,a−b)|. No temporal ports,
contact strengths or particle masses enter the spatial inversion.

| Uniform f | 1/κ in cells | Predicted δ in rad per two writes | Measured half-beat | I |
|---|---:|---:|---:|---:|
| −1, −2 | 28.2730–28.2786 | .0250062–.0250110 | .02500860 | .0500103–.0500204 |
| 0, −3 | 9.4290–9.4294 | .0750204–.0750221 | .07502130 | .1499902–.1499947 |

Assume absolute error 10⁻⁸ per spatial probability plus 10⁻¹² numerical
allowance. For z² allow twice their sum divided by wⱼ. Propagate the
endpoints through the positive square root, the two-point slope, the
intercept and the monotone functions above. The temporal half-beats
carry about 2.83·10⁻⁷ radians of allowed error. These are sensitivities
to probability errors at fixed preparation, without a counting claim.

## 2b · Does this weigh a free particle?

Under a common continuum square-root relation, the speed inferred from
a spatial pole would be δ/κ. The speed inferred from curvature would be
√(δ/I). Their ratio is dimensionless. With the above joint calibration,

    (speed ratio)² = [(δ/2) cot(δ/2)] [sinh(κ/2)/(κ/2)]².

This ratio compares two deductions from the same dispersion. The temporal ports independently test the splitting alone. The first factor decreases and the second increases with their respective
arguments. Combining adverse bounds puts the ratio above one by 26.03 to
26.07 parts per million on the first setting and 234.02 to 234.06 on
the second. A common rescaling cannot reconcile them. This tests the
continuum identification through the spatial pole on this branch. The
exact difference equation instead relates the sine and hyperbolic sine
variables through μ. The spatial result also survives adding an arbitrary
common price per lower. To use it as rest energy requires a physical
energy reference, a free localized branch and an independently identified
clock and momentum convention.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.spatial_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_spatial_gap"
~~~

The optional `--mounted` repeats the path check. Use `--packet FILE` only to
rebuild the extract from the pinned Collider packet.
