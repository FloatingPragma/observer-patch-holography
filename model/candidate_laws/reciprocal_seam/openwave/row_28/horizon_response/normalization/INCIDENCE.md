# One interior clock mark and eight straight tracks

[Five turns](pulse/turn/README.md) fix the interior radii in horizon units under the optical transport hypothesis. [Two successive turns](pulse/turn/TWICE.md) suffice with the common order hypothesis.

[Two return comparisons](pulse/README.md) suffice without a hand ratio if the same physical stations, prompt tracks and central event order are established. Either measured pulse sets a nonzero interior mark.

**A single inequality at an interior station can place both ends of
a diameter on the horizon.** No two distances need to be declared
equal, and no clock has to stand on the horizon. The geometric input
is which recorded marks share a light path, in which order.

On the Level 202 experiment the probe and a separate colour hand
both return the required number, **8/9**. Eight chains each have one
common rejection direction. These are calculated observer comparisons.
Their identification with physical light tracks and an elapsed proper
time ratio is still open.

[Exact and numerical replay](incidence.py) · [Records](lines.json) ·
[Controls](test_incidence.py) · [Scalar proof](Incidence.lean) ·
[Independent spatial test](README.md)

## What observer 0 can establish

Use the [same path and balanced pair](../../record_ball/recovery/README.md)
in both Level 202 surveys of release `20261203-electric-seams-v1`.
Observer 0 is at 1597151118. Its partner 1597151106 exchanges with a
fresh probe 1597150785. The hand is at 1597151113. The receipt checks
the path and pins both manifests, including radius 7904 SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The archive supplies the contacts. The controlled exchange settings,
parked faces, matched pure preparations, selectable frames, disclosure
and two-copy tests are supplied follow-ups.

For a disclosed word, x consists of the home sign means on its
surviving copies, here with Z zero. Record the fraction of original
attempts as well. These eight labels refer to the following readings.

| Mark | X | Y |
|---|---:|---:|
| A | −1 | 0 |
| O | 0 | 0 |
| B | 1/3 | 0 |
| D | 1 | 0 |
| P | 0 | 1/2 |
| Q | 0 | 1/4 |
| S | −1/5 | 2/5 |
| T | 1/7 | 2/7 |

For a step x to y keep the largest possible fraction p. The
[continuation theorem](../../record_ball/recovery/README.md#which-continuations-exist)
gives ‖x−py‖ = 1−p at this extremum. For distinct marks starting
in the interior, rationalizing the smaller root gives

    p = (1−|x|²) / [1−x·y + √((1−x·y)² − (1−|x|²)(1−|y|²))].

The removed table has rank one. The needed partner effect has one
eigenvalue 1 since its complement has rank one. Align the probe
frame and adjust the other eigenvalue by the exchange exposure.
One visit suffices. All rejected trials stay in the comparison.

On each listed chain, the two successive rejection tables lie on
the same ray. Equivalently the product of the two fractions is the
maximum fraction for the endpoints. This is checked symbolically and
by propagating the actual exchange matrices. On two independent copies
the [odd comparison](../../record_ball/recovery/vacuum/detector/README.md)
has zero probability on the combined rejections of each chain. Two
different nonzero rejection directions give a positive probability.
The control O → B → O, which reverses direction, gives **1/16**.

    B → O → A      O → B → D      O → Q → P      P → S → A
    B → Q → S      T → Q → A      B → T → P      S → T → D

For example O → B → D keeps 3/4 and then 2/3. In both steps only
the negative X line is removed. Reversing at B with the opposite
half exchange instead gives O again with conditional probability
2/3. Both visits in the return experiment have exposure π/2.

**An independent mark.** Send fresh copies at B to the calibrated
[first hand](../../record_ball/README.md#2-how-fast-do-two-hands-separate).
After aligning the two-colour frames from joint signs, compare opposite
shifts and normalize by the same mark at O. The reader takes no
survival probability as input. For the pure pair with coefficient
matrix g the ratio is 2|det g| after normalization. At B the two
squared singular values are 2/3 and 1/3, so its square is 8/9.
Independently the ratio of reverse to forward probability on
O → B → O is (2/3)/(3/4) = 8/9. This checks the hand with a different
readout. Both still belong to the conditional colour experiment.

## What physical premise would suffice?

Take a regular centred static de Sitter description with radius R.
Assume a fixed mark corresponds to one stationary position across
the comparisons, O is the centre, A and D are in the closed patch,
and P lies off the axis. The marks must be distinct. At A and D a
limiting position is allowed. A finite probe label supplies no claim
of arrival at a horizon in finite static time.

Require each listed triple to lie in order on a prompt light path of
that description, allowing the endpoints of the extended line as
limits. It is sufficient to establish that two consecutive prompt
legs also realize the prompt direct route between their endpoints.
At an ideal endpoint require convergence of the tracks. Equal infinite
travel times would not establish this. The test needs a correspondence between the
arrival boundary and the maximal-retention comparison. No particular
conversion from fractions to light times is needed. Finally, require
the squared static lapse at B to be **at most** the squared hand ratio
8/9. A single calibration of this inequality would suffice. None of
the clock ratios along other paths need be known.

Write y for the physical areal position divided by R. It is unknown,
and need not equal the measured sign vector x. The
[static metric](../../normal_transport/README.md)
divided by the squared lapse gives the optical line element

    dℓ²/R² = |dy|²/(1−|y|²) + (y·dy)²/(1−|y|²)².

This is the induced metric on the unit future hyperboloid at
(1,y)/√(1−|y|²). A unit-speed geodesic on that hyperboloid has
acceleration normal to it, hence proportional to its position. It
stays in a two-plane through the origin. Dividing by the time
component shows that its path in y is a straight chord. In the
static metric prompt paths minimize optical length, by setting the
null interval to zero. This argument concerns tracks in one effective
static patch, independently of any microscopic scheduling.

## Why both endpoints are forced

Use axis coordinates −a, 0, b, d for A,O,B,D in the optical ball. The
only restrictions so far are 0 < a ≤ 1 and 0 < b < d ≤ 1. The other
incidences give a harmonic quadrangle. The following calculation uses
no angles or lengths of its six auxiliary lines.

Work in the plane through A,B,P. Choose homogeneous coordinates making
A,B,P the three coordinate points and O = (1,1,0). Then Q = (1,1,t)
for some nonzero t. The two intersections S = AP ∩ BQ and T = AQ ∩ BP
give S = (1,0,t) and T = (0,1,t). Therefore D = ST ∩ AB has coordinates
(1,−1,0). On the physical axis represent A by b(−a,1) and B by a(b,1)
so their sum represents O. Their difference represents D, giving

    (b−a)d = −2ab,       1/b = 1/a + 2/d ≥ 3.

Equality requires a = d = 1. Independently the static lapse q at B
satisfies q² = 1−b². Thus q² ≤ 8/9 requires b ≥ 1/3. Both bounds
are attained and the two endpoints must lie on the horizon. The
[Lean proof](Incidence.lean) checks this implication. A flat or
anti-de Sitter regular static centre has squared lapse at least one
at every interior station and fails the same physical clock test.

If one additionally establishes that A and D belong to **one round
section** about O, only its proper area is needed. If that area is
the calibrated Level 202 value, the [area theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32)
gives Λ = 12π/(20·4²⁰² P★ ℓP²). This is a conditional implication.
Two points alone cannot certify the area of a general marked set.
Alternatively an independently timed physical O → B → O round trip
would give cT = 2R atanh(1/3) = R log 2. Its trial survival 1/2
supplies no elapsed seconds.

## Sensitivity and controls

* With exact incidences and q² ≤ 8/9 + ε, let b₀ = √(1/9−ε) > 0.
  Then a ≥ b₀/(1−2b₀) and d ≥ 2b₀/(1−b₀). On a single round
  section a = d = 3b, so its area is at least 1−9ε times the
  horizon area. Errors in identifying straight paths require
  separate propagation.
* Rescaling every sign vector by one half preserves every incidence
  but gives q² = 35/36 at B. The [controls](test_incidence.py) also
  allow unequal inward shifts of A and D by projective transformations.
  The [positive square-root assignment](README.md#how-to-distinguish-the-outstanding-distance-premise)
  bends the P,S,A line. A lapse alone likewise cannot certify the
  endpoints if the lines can bend.
* These comparisons leave open the physical identity of a prompt
  track. Changing the success fraction while keeping a normalized
  sign is possible on the enrolled path. Different conditional
  preparations need not occupy one physical stationary position.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization
.venv/bin/python -B -m "$m.incidence" | diff - "$d/lines.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Incidence.lean")
~~~
