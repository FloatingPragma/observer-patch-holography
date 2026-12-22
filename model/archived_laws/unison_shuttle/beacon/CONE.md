# A local offer and a distant loop reading

**The three-dimensional placement of passage G fails one conditional
causality test.** The test extends that placement over a longer history
and treats each offer and each reported loop as local. Under those
assumptions a change would have to travel more than two units in at
most two writes. The calibrated response differs from zero by 6.40
detector errors. The plane has no eligible pair that far apart. A
[refit in either dimension](REFIT.md) removes this conflict. A separate
contradiction on later paths survives every Euclidean replacement
that keeps the original five-write station calibration.

[Plan and prior inspection](CONE_PLAN.md) · [Reader](cone.py)
· [Measurements and ordered pairs](cone.json) · [Checks](test_cone.py)

## 1 · Preparation

On [ordinary Shuttle L3-1020040](../transit/README.md) receiver 0 uses
the survey delivered at seal. The 4,128 active writes precede delivery.
Each reference write counts $\pi/(6\log 3)$ on its origin's clock.
We take a write as one unit and use the aligned labels of the
[seven-write extensions](../transit/EXTENSION.md). The frozen placements
give one position to each of the 93 visited homes and three more stations.
Both place the sign at subluminal steps on the 190 closes of G.

The test covers the entire active history except the first and last
source writes. It keeps a home's position even before and after the
sign visits it. The placements, path and electric passage selection
use no quadrature errors of the loop meters. The exploratory checks
of those meters are listed in the plan. This is a retrospective test.

For every ordered pair of distinct placed homes take the first as
source. Use a contact last at both participants. The second home must
be a third party whose own record contains one of the contact's two
corner readings. The [delivery verification](../records.py) checks
the copies of each reading. Of 9,120 pairs, 644 admit that arrangement
and 633 have an odd last split. The report lists the 644. Every omitted
pair lacks this instrument. Within a comparison use one reading per
label and corner, choosing the least source then least reporter in
case of duplication. Different comparisons can reuse a reading.

## 2a · What follows from the measured turn?

Suppose that one endpoint changes its fresh offer enough to reverse
the order, holding the other fixed. For odd total the lower address's
gain changes by $-s$, where $s$ is +1 if the lower address won and
−1 otherwise. Since the contact is last at both homes, no other
transfer changes this write. Either winner leaves a discrepancy and
ensures another write on this neutral sphere.

Let $r$ be the orientation in the recorded ring and $u=rs$. On
writes $t\ge2$ the current links were already assigned. The fresh
hands do not steer the field. The [central drift](../transit/PHASE.md)
commutes with all other blocks. Hence the two ideal next loop traces
$A,D$ under the changed offer equal the actual ideal traces times
$\exp(-iu/9),\exp(iu/6)$ respectively. This implication uses the
calibrated Shuttle update on the two choices. No second repair was run.

Use the actual four quadratures at label $t+1$ for $A,D$ in

$$
C=u\,\Im\left[0.4(1-e^{-iu/9})A - 0.6(1-e^{iu/6})D\right].
$$

This estimates the signed change of the imaginary combination between
the actual and reversed offers. With independent Gaussian quadrature
errors of variance 3 the error variance of the mean over $N$ distinct
readings is

$$
\frac{6}{N}\left[0.16(1-\cos(1/9))+0.36(1-\cos(1/6))\right].
$$

Condition on the route, placements and ideal signals. The detector
calculation estimates a calibrated response. The route can depend
on the odd winners, so treating those winners as independently
randomized after choosing the route would be invalid.

For **even totals** reversing the order leaves both outputs of the
split unchanged. The signs are independent fair choices conditional
on the route and traces. At each contact and label sum $r(0.4\Im A-
0.6\Im D)$ over retained corners into a weight $w$. Use
$\sum sw/\sqrt{\sum w^2}$. The bound $\cosh x\le e^{x^2/2}$ gives
two-sided probability at most $2e^{-z^2/2}$ for absolute score at
least $z$. A missing sample has no score.

Divide 0.01 by 20,000 for the ordered pairs, aggregates and exploratory
checks in this family. The two-sided Gaussian and sign cutoffs are
5.02632 and 5.51395 rounded up. The allowance covers detector errors
and even sign comparisons on this history. It does not cover a search
over placements or physical hypotheses.

| Separation above | Fit | Odd readings | Signed change | Detector errors | Even readings | Even score |
|---|---|---:|---:|---:|---:|---:|
| 1 | Plane | 343 | 0.07867 | 7.70 | 16,882 | 1.68 |
| 1 | Space | 725 | 0.10349 | 14.72 | 49,596 | 0.95 |
| **2** | **Plane** | **0** | — | — | 0 | — |
| **2** | **Space** | **81** | **0.13471** | **6.40** | 8,274 | −1.04 |
| 3 | Plane | 0 | — | — | 0 | — |
| 3 | Space | 10 | 0.18729 | 3.13 | 37 | −0.15 |

The 81 measurements give an interval of **0.02896 to 0.24046**
rounded outwards. There are 18 eligible ordered pairs above two
in space. Deduplication leaves 14 pairs and 72 source contacts.
The 81 entries in `far` store the source label, corner, origin,
reporter, edge, $u$ and the four actual next readings. Source labels
range from 2 to 855. Thirteen fall within 561–750 and none after
the 900-label range study. Across all distances 13 ordered pairs
individually resolve the change. None above two does. No even
comparison crosses its cutoff.

## 2b · The extra localization assumptions

Suppose the following hold together in the effective chart.

* The source's opening offer is independently changeable **there**
  after its preceding close $t-1$. The same chart and alignment
  apply through the response in either choice.
* The third party receives the loop reading locally by its own
  close $t+1$. Any influence of the source offer travels at speed
  at most one. This applies even through a common meeting point.
* All these homes keep the fitted positions across the tested
  history. The chart uses the same units for station ranges,
  propagation of the turn and the aligned reference intervals.

Then every retained measurement at distance above two must have zero
response. The 81-reading result contradicts that conjunction for this
space placement at the stated detector allowance. The seven-write
allowance for route waiting cannot accelerate a causal influence.

**Exact geometric example.** On label 3 the last contact of 345 and
347 has offers approximately −5.249 and −4.734. Home 84 records corner
253 on label 4. The space coordinates of 347 and 84 in units of
$1/200000$ are $(470986,-399358,220630)$ and
$(777331,-352585,-350691)$. Their squared separation in those small
units is 422,442,657,595, above $400000^2$. The plane gives
2,039,209,380. This example checks the geometry. The statistical
conclusion uses the aggregate.

The one-unit sensitivity test would exclude both placements if the
available propagation interval were restricted to one write. At three
units the comparison is inconclusive. The two-write plane test is empty.
These results leave open a shared ring instrument with distributed
support, an offer whose value was already available earlier, another
position assignment, or different timing. A fitted trajectory, a
calibrated local response and a measured physical flight are separate
claims. No minimum dimension or gravitational coupling follows.

## Replay

The reader reconstructs the survey at 0 and repeats at 1279. The
second computation uses the higher endpoint's word, triangle
orientations, a dictionary of distinct readings, real trigonometric
coefficients and a separate summation by fair sign. Maximum numerical
difference was below $3\times10^{-16}$. These are two checks of the
same observations. Run from the repository root.

~~~sh
p=model.candidate_laws.unison_shuttle.beacon
python -m "$p.cone" ../runs/shuttle-L3-1020040
python -m pytest -q model/candidate_laws/unison_shuttle/beacon/test_cone.py
~~~
