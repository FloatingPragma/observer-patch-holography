# Can one observer infer Λ from four charged intervals?

Observer 0 is the launch clock in the survey. The survey does not identify its home with the first timed plate or calibrate their relative rates. The exclusion works at every common positive clock gain.

**Yes on a qualified static vacuum annulus.** A receiver on the first
plate compares four increments of radial light time and four charging
works per squared charge. The comparison determines Λ in that clock's
units, even with an unknown interior mass and an unknown common work
unit. One more interval tests the prediction.

**The Level 202 comparison fails on the proposed surfaces.** Observer 0
uses actual signal returns to group the respondents. The first three
work readings at one launch fit a flat region exactly. A separate
bound on the fourth reading excludes that fit, and indeed every mass
and either sign of Λ on the specified spherical branch. This excludes
one interpretation of these records. It gives no physical value of Λ.

[Selection](DESIGN.md) · [Measurements](record.json) · [All return marks](marks.json.gz) ·
[Reader](read.py) · [Inference and proof](PROOF.md) · [Scalar implications](Price.lean) ·
[Independent checks](test_front.py)

## How the observers choose the terminals

Use the [same two surveys](../../README.md) of release
`20261203-electric-seams-v1`. Both manifest digests and the port hash
are in the receipt. The aperture is archived. All subsequent contacts,
meter readings, times and charging comparisons are simulated follow-ups.

Observer 0, owner 1597151118, starts one positive unit transfer in
sorted link order at a time, using each of its three links on
separate preparations. Compare a full exchange against parking, with
matched incoming fields and no magnetic change at launch. For a second
transfer at a candidate reply port, keep a colour and a neutral upper
single ready there. The two ports are disjoint. Each needs one colour,
so add a third colour and one lower weak stock off those ports. A
spanning tree on the connected survey supports the balanced charges,
as in the [layer preparations](../layers/README.md). The common field
drops out by linearity. The signed mark is one charge third.

For every receiver choose the first free comparison with a nonzero
difference on any of its incident links. If several fire together
use the largest absolute reading, preferring disjoint links and then
sorted addresses to break ties. At that appointment let the named
receiver use the marked link to send a reply. Compare the result at
observer 0 against the same call with the reply withheld. Use separate
trials per addressed responder. On a further control hold the reply
for one additional comparison. Count from the end of launch on
observer 0's continuing record under [c2, c3 and c6](../../../../../SPEC.md#declared-construction).
The controller uses matched mean readings and no turnaround time in
free comparisons. A [different experiment](../echo/README.md) measures
a coherent return at a catalogue pair. The present test takes no
single-copy sensitivity or automatic reflection for granted.

For the oriented face columns C and calibrated corner counts n, let
K = −C diag(2/(3n)) Cᵀ. With no later current the response matrices
are L₀ = I, L₁ = I+K, Lⱼ₊₁ = (2I+K)Lⱼ−Lⱼ₋₁. They are symmetric
monic polynomials in K of degree j. The first nonzero entry from the
launcher to a distinct reply link at j therefore equals the reverse
entry of Kʲ, with all lower entries zero. The reader checks the
complete dependence region of each outgoing step, the two-variable
update and the signed reverse powers separately. Reciprocity applies
on every completion. No far exterior is clamped for the return.

Thus the remote mark at j gives a return after 2j free comparisons
and the delayed mark after 2j+1. The [tests](test_front.py) also
advance a reply from each of the six ranges per launch. The compressed
data give one list per launch in table order. Rows give responder,
j, the two reply addresses, signed receiver and return differences,
prompt and delayed return counts. The weakest selected mean is
1/382637520 in magnitude. An absolute error strictly below 10⁻⁹
on each difference with a 10⁻⁹ threshold distinguishes these arrivals
from all preceding zeros. Exact calculations select ties. This is a
required instrument sensitivity, not a claim about sampled precision.

## Which measured work belongs to a timed interval?

Use respondents at j = 1, 2, 3, 4 and 6. The clock origin is arbitrary.
Each later half-return minus the previous one gives the next interval.
For a radial interpretation require stationary targets, direct prompt
rays, a common proper clock unit, and the same effective shells in
the charging experiment. We allow a separate preparation on each
trial, with the same geometry and no backreaction.

For each of the first three intervals enclose the owners through the
lower time. Fill any silent component completely surrounded by that
set at its voltage. No time is assigned to the silent owners. Check
that **every** outward link has its inside and outside ends at the
two stated times. A direct link from 1 to 3 at the third launch
breaks this test. The other two launches have a link from 4 to 6,
so a survey requiring a separate plate at 5 would fail there.

Write m for the number of crossing links. On matched copies use
[disjoint groups of full transfers](../layers/README.md) on each
tested boundary. Subtract the measured linear background work.
The signed changes add to a gradient with unit drop on each
crossing and zero elsewhere. Cauchy's inequality gives the minimum
squared norm per squared charge w = 1/m. The constant work factor
1/(2κ) = 1/36 is common. This is a quadratic comparison of field
differences. The [electrode phase test](../tick/README.md) shows
why the absolute work change against another background can differ.

| Launch peer | Responders through 6 | First three m | Mass-free prediction of 1/w over 4 to 6 | Upper bound from the terminals |
|---:|---:|---|---:|---:|
| 1597151106 | 643 | 12, 20, 30 | 24 | 2377/162 |
| 1597151113 | 555 | 5, 15, 28 | 45388/1935 | 2219/162 |
| 1597151119 | 599 | Bypass at 1 | Inapplicable | Inapplicable |

For the fourth measurement let every owner outside the two electrodes
carry zero **added** net charge individually. Take any test numbers
V with value one through the time-4 surface, zero from the time-6
surface on, and initially 1/2 between. Hold the two sides fixed.
Twice replace each intermediate value by the mean of its three
neighbours, using the owner's old value for each missing contact.
These are arithmetic comparisons, with no clock attached. Five
unmarked owners participate in each intermediate set.

For any transfer d from one electrode to the other carrying total Q,
summation by parts gives Q = Σ dᵢⱼ(Vᵢ−Vⱼ) up to sign. Hence

    w = min Σ dᵢⱼ² / Q²  ≥  1 / Σ (Vᵢ−Vⱼ)².

Only the touched links matter. The reader verifies coverage, checks
each term's unit response by separate disjoint exchanges and sums
with the indicated weights. No fractional transfer, equilibration
or solution of an unknown exterior is needed. Both denominators
are below 15. An independent numerical solve with all passive
sites floating gives 11.75547 and 11.73926. The exclusion uses
only the rational bounds.

This tests the specified work and arrival assignment, including
its fixed calibration and ordered spherical surfaces. Other records,
meter thresholds, spatial reconstructions, a nonvacuum source or
nonuniform clock conversions require their own comparisons. The
[calibrated horizon identity](../../../static_cap/README.md) remains
open.

## Replay

From the research checkout, with Python, NumPy, SciPy, NetworkX and pytest,

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/front
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.front
python3 -B -m "$p.read" | diff - "$d/record.json"
python3 -B -m "$p.invert" | diff - "$d/controls.json"
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Price.lean")
~~~

Pass `--mounted` with the [observations path](../../../../../RUNS.md#local-data-and-collider)
to the reader to check both surveys. The `--marks` option writes a
gzip file. The tests compare its decoded values.
