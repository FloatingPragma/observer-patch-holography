# What home 0 learns from returning charges

**Home 0 can follow 66 journeys out and back on five settled
Shuttle spheres.** Under a calibrated electric dipole interpretation,
the positions occupied over each history have a measurable spread
along every axis. A curved screen already explains this result.
The records tested here leave open whether a charge ever needs
a position inside the screen.

[Selection](PLAN.md) · [Paths and receipts](survey.json) ·
[Clock bounds](radial.json) · [Electric readings](MOMENT.md) ·
[Extent, speed and focusing](SPEED.md) · [Clock signs](HAND.md)

## 1 · Track one sign until the records lose its identity

These are new readings of the [same five ordinary neutral L3
settlements](../REPLAY.md), each with 1,280 homes. The forward
Collider runs and the second service order used the full law.
The [reader](../transit/surveys.py) checks the pinned manifests,
delivery and final single loads. Each calculation uses one
receiver's copy of the active reports after delivery. The studies
are retrospective. They add no starts.

At a close write $q_i$ for home $i$'s load minus one. A double
has sign $+1$, a vacancy $-1$. Follow either sign through
exchanges with singles. A meeting of **any** two nonzero signs
ends both identities, even when equal. An absent identification
therefore need not mean disappearance of charge.

[Forward tracking at 0](survey.py) and [reverse tracing at
1279](audit.py) agree on every predecessor, charge and excursion.
The five numbered archives hold `charge` and `parent`. Entry
`parent[t-1,i]` is the home at close $t-1$ of the sign now
at $i$ at close $t$, or $-1$ if unidentified. Across 20,034,560
home reports at active closes, 136,738 steps preserve identity.
Of these 119,831 change home.

## 2a · Time spent away on one local reference

Start on the last close of a sign at 0 before it leaves.
Stop on its first return, requiring an intervening close away
and uninterrupted identity. The difference counts active writes
at 0, each worth $\pi/(6\log 3)$ on its reference. Every
intermediate home is a possible destination. Count it once
per excursion. Compare consecutive trips visiting the same
destination on the same sphere.

| Start | Closes | Steps | Returned sign | Trips | Destinations | Repeated | Longer / shorter / equal |
|---|---:|---:|---|---:|---:|---:|---|
| 717002 | 4,388 | 31,286 | Double | 6 | 17 | 4 | 3 / 4 / 1 |
| 818010 | 514 | 7,106 | Vacancy | 1 | 2 | 0 | — |
| 919006 | 1,717 | 15,644 | — | 0 | 0 | 0 | — |
| 1020040 | 4,128 | 25,994 | Double | 29 | 262 | 134 | 181 / 235 / 1 |
| 1130007 | 4,905 | 56,708 | Vacancy | 30 | 104 | 41 | 78 / 62 / 4 |

The 179 repeated destinations count sphere and home together.
Requiring the same sign gives the same counts. Only excursions
3 and 4 on 1020040 overlap, with separate destinations. Indices
start at zero in [the tables](radial.json). Each entry gives
trip index, departure, return, first and last destination close.

### Can the very same carrier make both trips?

[Continue tracing](repeat.py) between excursions, even across
holds at 0. The [additional check](repeat.json) names each
carrier by its first departure. Of 27 returning carriers, nine
revisit at least one destination. They give 165 carrier and
destination pairs at 151 distinct destinations across the
five spheres. Comparing consecutive trips of the same carrier
to the same destination gives 125 longer, 225 shorter and two
equal durations. [Counting each pair of trips once](test_repeat.py)
gives 34, 46 and two. One positive sign alone makes 18 trips
on 1020040 from 2308 to 3673, including the visit to 572.
It contributes 306 of the 352 comparisons. Waiting and wandering
can lengthen a return even on a static screen.

## 2b · Combining station clocks without fixing their offsets

On 1020040 the double **0 at 3155 → 572 at 3366 → 0 at 3419**
takes 264 writes. Its [electric trail](../beacon/RETURNS.md)
distinguishes the recorded order from reversal. The [five-station
analysis](../beacon/RANGES.md) bounds the one-way minimum by
132 writes. Including every identified step reduces the upper
bound to **seven**. This inference uses more clocks.

Assume a stationary reciprocal travel metric $D$ in units of
one reference write at a fixed speed limit. Each home has equal
rate and an unknown constant additive offset $b_i$. On every
recorded change $i\to j$ between consecutive closes require
$D_{ij}\le1+b_j-b_i$. Let $g_i,h_i$ count shortest directed
paths out from 0 and back. On 1020040 one outward chain is
0 → 129 → 139 → 216 → 218 → 220 → 537 → 572. Its successive
destination labels are 3480, 1480, 68, 204, 569, 1545 and 3366.
The [two chains](test_radial.py) add inequalities across different
times. Neither describes a seven-write signal sent by 0.

Summing along each chain cancels intermediate offsets. Set
$R_i=(g_i+h_i)/2$ and $B_i=(h_i-g_i)/2$. Then

$$
D_{0i}+|b_i-b_0-B_i|\le R_i.
$$

The [finite proof](Radial.lean) gives the bound, the offset
tolerance, joint attainment and the triangle constraints.
The [graph calculation](radial.py) uses 1280 for an unreachable
direction. Replacing every missing length by any larger common
number preserves the path inequalities. This proves that the
corresponding ranges lack a finite upper limit from these steps.
With aligned clocks the undirected hop distances suffice and
attain all aligned limits on a line.

| Start | Directed changes counted once | Finite destinations | Aligned | Largest finite $R$ | Tight steps away from 0 | Forced zero lengths |
|---|---:|---:|---:|---:|---:|---:|
| 717002 | 11,027 | 1,279 | 1,279 | 15.5 | 5,732 | 350 |
| 818010 | 4,580 | 1,235 | 1,245 | 22 | 3,087 | 417 |
| 919006 | 7,863 | 1,278 | 1,278 | 17 | 4,481 | 401 |
| 1020040 | 10,276 | 1,279 | 1,279 | 15 | 5,391 | 331 |
| 1130007 | 14,607 | 1,279 | 1,279 | 13 | 6,893 | 319 |

The relaxed positions $X_i=R_i e_1$ with $b_i=B_i$ meet all
bounds at once. On a step with $g_j=g_i+1$ or $h_i=h_j+1$,
attaining both radial maxima forces $D_{ij}=|R_j-R_i|$.
In Euclidean space two positive radii satisfying this equality
lie on the same ray. The tight steps connect all finite
destinations even after removing 0 on each sphere. Thus joint
attainment puts every such destination on one ray and forces
coincidences. For distinct homes, approach those limits with
$X_i=(1-\epsilon)R_i e_1+\epsilon i e_2/(2n)$ and
$b_i=(1-\epsilon)B_i$, where $n=1280$ and $0<\epsilon<1$.
The added separation costs less than the slack $\epsilon$.

Timing alone also permits arbitrary contraction. The [independent
electric measurements](SPEED.md) exclude both collapse and
simultaneous radial saturation under the stated calibration.
Agreement on the reports does not fix a physical speed limit,
the orientation of any clock or an expanding volume.

## Replay

From the repository root use the [Shuttle environment and four
archive commands](../REPLAY.md) and [the fifth run](../beacon/README.md#replay).
The offline commands use the included summaries and integer
witnesses. A fresh optimization can choose other equally good flows.

~~~sh
p=model.candidate_laws.unison_shuttle.journeys
d=model/candidate_laws/unison_shuttle/journeys
work=$(mktemp -d)
for part in radial repeat rank scale speed width
do
  python -m "$p.$part" > "$work/$part.json"
done
python -m "$p.speed" "$work" > "$work/optimized.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Radial.lean" && lake env lean "../$d/Speed.lean")
~~~

For a full remeasurement supply the raw directories separately.
The audit commands check the committed results against the other
receiver. Use numerical tolerances as in the tests for meter
arithmetic across machines. Verify charge and identity exactly.

~~~sh
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 \
       ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040 \
       ../runs/shuttle-L3-1130007
python -m "$p.survey" "$work" "$@" > "$work/survey.json"
python -m "$p.moment" "$work" "$@" > "$work/moment.json"
python -m "$p.hand" "$@" > "$work/hand.json"
for part in audit audit_hand audit_moment
do
  python -m "$p.$part" "$@"
done
~~~
