# Can the same pulse calibrate the area of an ordinary cell?

**Two ages at two boundaries can measure curvature in units of the
inner area, under the conditions below.** They eliminate the unknown
volume change and the entropy per unit area. One independent volume
change in local radius units would then give the area in ordinary
Planck units. Three ages already reject this interpretation of the
tested disks, even allowing an unknown fixed gain on each cut.

[Calculation](read.py) · [Exact comparisons](record.json) · [Checks](test_ordinary.py)
· [Scalar proof](Ordinary.lean) · [Pulse experiment](../../row_26/vacuum_release/retarded/cold/region/disk/causal/NOTE.md)

## A comparison at fixed energy

Use the same occupied preparation at either of two ages while the
whole displacement is still inside both cuts. At each age, take
either sign with probability p/2 each, otherwise the blank. Keep
the launch label from the receivers. The two groups read the slopes
of their regional entropy excess over the blank at p = 0. Take
**earlier minus later** at each cut, giving x on the inner cut
and y on the outer cut. The work per occupied preparation is
conserved. An exterior response established before the pulse can
be nonzero and common to the two ages. This differs from requiring
balance for adding a new source to an unchanged exterior.

Require the following physical identifications for this test.

* The blank survey has concentric round cuts of areal radii a and b,
  0 < a < b, inside a static patch. The common blank is a time-symmetric
  slice of constant-curvature vacuum, with fixed stress reference and
  k = Λ/3. Use the same regional entropy and survey prescription at
  each age. On an evolving slice the spatial curvature need not equal
  Λ/3.
* At fixed survey labels the area response of each cut separately
  and the proper volume response of the intervening annulus
  are unchanged between the two ages. The [causal calculation](../../row_26/vacuum_release/retarded/cold/region/disk/causal/NOTE.md#one-launch-then-no-bookings)
  establishes equality of the restricted exterior instruments. Their
  ability to determine that entire annulus is an additional premise.
* Assume the [fixed-volume first law](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1027-L1055)
  with common coefficient η for these blank-subtracted bulk slopes.
  The mixture uses a one-sided derivative, so stationarity here must
  be established separately. A one-sided maximum alone is insufficient. The blank-subtracted excess vanishes
  identically on the blank family, so shifting a cut to restore volume
  adds nothing to its entropy slope. This uses differentiable survey
  changes and a common regional algebra prescription. Include any
  moving-blank contributions to the full first law and any other
  residuals in the error budget.

Let U be the age difference in the enclosed volume response at fixed
labels. The annulus hypothesis makes U the same at both cuts. The
blank radial line element is dR/q_R with q_R² = 1−kR². Consequently
dA/dV = 2q_R/R. At fixed volume the area difference is −2q_R U/R.
The first law gives

    a x = 2η q_a U,       b y = 2η q_b U.

For B = b²/a² and z = k a², eliminate U and η to obtain

    B(1−z)y² = (1−Bz)x²,     z = (x²−B y²) / [B(x²−y²)].

Use nonzero changes of the same sign with |x| > |y|. A nonnegative
curvature requires B y² ≤ x² and 0 ≤ z < 1/B. In de Sitter z is
the fraction of horizon area on the inner sphere. This tests a
proposed horizon fraction without using an absolute cell size.

## What an additional survey would supply

Measure u = 3U/(4πa³) independently, for example from a proper volume
survey in local radius units at both ages. This normalization uses
the Euclidean comparison volume, even on the curved blank. Require
the [ordinary coupling](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4783-L4796)
η = 1/(4ℓ_P²), with x in nats per unit p. Then

    A_a/ℓ_P² = 6x/(q_a u),     Λℓ_P² = 2π z q_a u/x.

If N independently identified cells partition that proper area
equally, their area P in Planck units is 6x/(N q_a u).
For z > 0 the de Sitter horizon has area A_a/z. In units of
that same cell area this gives **N/z cells** even without u.
An independent census could test the proposed count this way.
Applying it to Level 202 requires a common area conversion and
identification of the counted screen with that horizon. No area,
volume or boundary weights of the calibrated physical survey were
read from the two disk entropies.

**Scale control.** Take B = 16/9, x = 2/25, y = 9/200. Both synthetic
controls recover z = 9/25 and q_a = 4/5. With N = 9, u = 1/24 gives
P = 8/5 and Λℓ_P² = 3π/10. Halving u gives P = 16/5 and Λℓ_P² = 3π/20
at identical entropy readings. Both imply a horizon of 25 cell
areas. The absolute scale still needs its own record.

## What the two disk groups return

Use all eligible ages on the [regular periodic pilots](../../row_26/vacuum_release/retarded/cold/region/disk/causal/readings.json).
The central single tour returns its stock with 38 exchanges and has
work 1/18. The smooth profile is supplied separately. These are c2–c5
follow-ups on periods 192 and 384. They are separate from the Level
202 archive. The [original reader](../../row_26/vacuum_release/retarded/cold/region/disk/causal/pulse.py)
uses high-precision Gaussian reductions. Here the hash pins the
printed slopes and the tests treat those decimals as exact rationals.

First assign the area ratio by counting the registered regular faces
inside 8 and 16 pitches, B = 931/241. These are the full oblique disks.
The identity 4(i²+ij+j²) = 3i²+(2j+i)² allows either coordinate
to extend to 2R/√3. Each regular face has the weight
of two owners. This is a proposed assignment to the proper cuts.
All sixteen contrasts with age zero give B y² > x² even with 0.000012
absolute error per printed slope. Negative apparent z here rejects
that joint interpretation. It gives no inference of negative Λ.

| Period | Pulse | Apparent z across the comparisons with age zero, first to last | Minimum error per slope for any common ratio |
|---:|---|---:|---:|
| 192 | single | −0.03026 to −0.03441 | 0.000018079 |
| 192 | smooth | −0.02019 to −0.02023 | 0.000001214 |
| 384 | single | −0.02296 to −0.02689 | 0.000017482 |
| 384 | smooth | −0.00572 to −0.00576 | 0.000001566 |

**Remove the area assignment.** At fixed positive conversion on
each cut the pairs of slopes must lie on one line of positive
slope r. This also allows unknown fixed offsets. Let x,y be any
earlier-minus-later pair of changes, positive here. Allow each
individual slope to move by at most ε. A common intercept exists
exactly when the intervals for that intercept intersect, equivalently
when |y−rx| ≤ 2ε(1+r) for every pair. Put t = r/(1+r). Then the
intervals for t have centres y/(x+y) and radii 2ε/(x+y). Two such
intervals from changes (x,y) and (v,w) require

    ε ≥ |yv−xw| / [2(x+y+v+w)].

The maximum is attained because intervals intersect when they
intersect pairwise. The receipt verifies an attaining 0 < t < 1.
The binding ages are 0, 4 and 6 on the single tour and 0, 1 and 2
on the smooth profile, separately on each period. Two ages with
positive changes always permit a ratio. The thresholds are
sensitivity requirements, without a claim that errors from the
transfer to physical disks or a wave limit are this small.

From the repository root, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.ordinary_area
d=model/candidate_laws/reciprocal_seam/openwave/row_28/ordinary_area
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Ordinary.lean")
~~~
