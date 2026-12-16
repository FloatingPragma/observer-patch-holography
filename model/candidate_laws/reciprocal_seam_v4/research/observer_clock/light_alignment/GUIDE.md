# Can just two homes compare the charged clock?

**2a · Each of the two sender homes recovers all nine other
label correspondences on both Level 4 preparations.** With
96 shared accepted copies per calibration stop, the chance
of any false match is below .00070 for the stated windows.
Both references recover the four reserved arrival records.
Two price readings measure different half splittings and
different inverse band curvatures on the same registered path.

[Design](GUIDE_PLAN.md) · [Calculation](guide.py) ·
[Tests](test_guide.py) · [Earlier three-home comparison](JOINT.md)

The [work comparison](TRANSFER.md) uses these labels for
charged current and energy readings. A [reference pulse](REFERENCE.md)
lets each receiver predict its deposit at zero current.

## Which apparatus?

Use [the charged guide](../../../openwave/row_30/README.md)
on Level 4, `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The five cell pairs are (1207,1204), (1192,1236), (1239,1238),
(1244,1247), (1245,1237). Keep the matching fields for each
lower location, the held colours and the fixed exterior of
each setting f separately. These are small calculated
follow-ups to the registered guide.

Use 1239 and independently 1238 as the reference. Each holder
counts continuing records including waits. On calibration
copies choose one initial location uniformly. The one-lower
sector then has density I/10. Every matching is unitary, so
the occupation probability of every home stays exactly .1.
No frequency trace distinguishes one stop from another.

Supply fresh independent preparations for each stop and
a controller that ends each joint release. Preserve the ordinal
of the copy inside a packet. Two homes need only their own
yes/no strings in that order. On the same copy at most one
can report yes. The ability to request joint stops and retain
copy order is supplied. The readings register local labels
on that apparatus. They establish no absolute duration.

## Why 96 copies?

Use reference stops beginning at 32, keeping one of every
one or two writes for 32 packets. At another home give the
reader 87 packets with a local zero shifted by a hidden
amount. Using seed 2026121503 the harness assigns starts
between 0 and 24. Try all 25 starts and both strides.
Reject a candidate on the first simultaneous yes. The
calibration uses neither the holder's place nor a measured
signal speed.

For a wrong map at most one of the 32 pairings can compare
the same true stop, since two distinct affine functions
agree at most once. Draw an edge between the true stops of
each remaining pair. The two increasing lists give at most
one incoming and one outgoing edge at every stop. There is
no cycle. The least index in a cycle would be mapped upward
and have a larger predecessor mapping downward to it, which
violates monotonicity. The paths therefore contain a matching
of at least 16 edges. The [test](test_guide.py) also enumerates
all offsets and strides.

On each of these disjoint pairs, independent stops give a
double yes with probability .01 per copy. The true map
never gives a double yes. The chance of accepting any
false map on the two fields, two references, nine listeners
and two sampling rates is bounded by

    2 × 2 × 9 × 2 × 49 × .99^(16 × 96) < .00070.

All 72 fits are unique and correct in the seeded replay.
Rotating the other home's copy order by one destroys every
match. A stationary control with exchange disabled also
recovers every map. The information is in shared occupancy
and the fresh copies. Clock registration alone establishes
no motion.

## Predict a charged signal separately

Keep the label offset unchanged across preparations. With
fitted start x, the other home's label for write n is
x+n−32. Opening all four consecutive labels requires access
to the intervening writes when the reference is subsampled.

Use [the one-contact calibration](../../../openwave/row_23/guide_price.md)
at 1239 on separate copies. Let p be the transfer probability,
u the odd exchange probability, z = 1−2u. On the positive
short branch set

    c = 1−z²/(2p),    δ = acos c,    sin² w = p+(1−c)/2.

For the two [opposite phase launches](../../../openwave/row_27/turn_clock.md)
the first contrast has magnitude 2√p cos w times p^(n−1).
The first factor follows from √p = g sin(w)/w and the two
central amplitudes. Each further edge on a first-arrival
path contributes p. Compare the plus rate less the minus
rate at 1204, 1236, 1244 and 1245. With threshold .05
the four first writes are 4, 2, 2, 4. Their signs are
negative, negative, positive, positive. On both fields the
magnitudes at the near pair exceed .498 and at the far
pair exceed .1245. Predictions and direct release
probabilities agree within 10⁻¹². Absolute errors below
.02 on each rate preserve these first crossings.

## How much of a mass reading is this?

For the [measured branch](../../../openwave/row_26/turn_pitch.md)
cos ω = c−p(1−cos k), with pitch k per cell and angle ω
per two local writes. Thus ω′(0) = 0 and the reciprocal
of ω″(0) is sin δ / p. This is a local inertial parameter
of an envelope dispersion. The interval calculation uses
the [wave reading tolerance](../../../openwave/row_30/waves.py)
of 10⁻⁹ per probability, separately for both instruments.
It is an assumed calibration for calculated rates. The
96-copy bound applies only to label registration.

| Exterior f | Half splitting from contact | Inverse curvature from contact | Inverse curvature from waves |
| ---: | ---: | ---: | ---: |
| −1 | .025008596 to .025008602 | .050015335 to .050015347 | .050014890 to .050015792 |
| 0 | .075021292 to .075021299 | .149992453 to .149992466 | .149991906 to .149993012 |

For the wave comparison infer c from the three central
returns at zero pitch. Repeat at .1 and infer p from the
difference of cosines divided by 1−cos(.1). A separate
finite-difference check uses .001 and .002, eliminating
the leading quadratic error of the curvature estimate.
Its reciprocal agrees to .00000002. This last number is
a numerical comparison.

Reversing the gradient with f = −2 preserves the first
gap and reverses the signed contact detuning. Adding
.413 per write to the whole fixed-number sector leaves
the probabilities unchanged. A comparison that transfers
the lower between sectors with an independent work store
is still needed. The guide establishes no electron
identification or conversion to eV.

Run from the repository root with

```sh
python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.guide
```
