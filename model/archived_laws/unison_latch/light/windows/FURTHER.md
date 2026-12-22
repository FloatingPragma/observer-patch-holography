# Two arrival windows in the earlier Latch data

**2a and 2b · Retrospective.** On L1 opening 202612905 two
receivers of a single pulse give one time window. A different
pulse gives the next window. This permits the [new test](PLAN.md)
without choosing whether the changed gain or the first changed loop
dates the second pulse. Each comparison uses actual [Latch](../../law.py)
settlements from the [earlier experiment](../refinement/README.md).
No new runs or fitted times enter this read.

[Reader](further.py) · [Complete timing panel](further.json) ·
[Independent checks](test_further.py) · [Opening receipts](../refinement/aperture.json.gz) ·
[Later receipts](../refinement/later.json.gz) · [Repeat receipts](../refinement/repeat.json.gz)

## What observers compare

Observer 8 can read loop 12 in its own face and compare other loop
reports after delivery. Time $t$ is the zero-based origin loop
index. Gain write $w$ is one-based. The period is conditionally
$\pi/(6\ln3)$ on the common calibration. For matched preparations
take the maximum absolute change of the four readings per loop.
Keep the first value above $10^{-10}$ and check $10^{-12}$ and
$10^{-8}$. Use the nearer of two source endpoints in the
[declared angular frame](../refinement/chart.py). The table uses
$U=72^\circ$, $B=108^\circ$ and $C=\pi-\arctan(2)/2$ in radians.

| Preparation | Loop | Angle | First t | First competing gain could register at | Absolute change at first t |
| --- | ---: | --- | ---: | ---: | ---: |
| Opening 43 ±0.001 | 12 | U | 2 | none in trace | ≥3.33e−7 |
| Same shift | 11 | C | 5 | none in trace | ≥2.31e−9 |
| Exchange 75 at w=2 | 16 | U | 4 | 5 | 9.15e−4 |
| Same exchange | 2 | C | 7 | 8 | 8.88e−6 |
| Exchange 68 at w=3 | 23 | B | 6 | 7 | 7.35e−5 |
| Same exchange | 25 | B | 6 | 8 | 1.00e−4 |

In each listed case all earlier readings agree exactly with the
control. The coarsest threshold moves 43→11 to time 7. The earlier
10→12 comparison at C likewise moves from 5 to 7. In a retrospective
search for the strongest C reading, opening 20 gave times 2 and 5
at 27 and 18 under all three thresholds and both signs. That pair
was selected with knowledge of its readings.

## Isolation and the cases that fail

A changed gain in write $i+1$ first enters links for loop time $i+1$.
One later update can carry the effect across one more incidence step.
Consequently the earliest possible effect at vertex $v$ is
$i+1+$ the edge count from the nearer incident vertex to $v$.
The [native link update](../../../unison_loom/connection.py) gives
this lower bound even when appointments, signs or later gains change.
The offers are matched except at the specified intervention. Gains
and initial links are the inputs to the subsequent loop dynamics.

The reader excludes exactly the designated gain, retaining all
later changes on that same seam. It checks every remaining transfer
against each detector's full past through the specified deadline.
An exchange in write one also changes the initial link and cannot
isolate the gain. An independent test propagates the competing
inputs forward through successive sets of vertices. A possible
competitor on the first observed hit disqualifies it. To use
silence only through time 6, check isolation through 6. A competitor
on 7 then leaves the earlier observation intact.

On 905 only contact 75 of the three write-two exchanges has a clean
U and C pair. The alternatives 68→4 and 66→6 at C already face
possible competing gains at 6 and 4. For write-three contact 68,
vertices 27 and 29 at B face a competitor on 6. The previously
excluded 68→12 comparison remains contaminated. In particular,
the write-three change at 69 on 904 cannot supply a clean B
reading. All four candidate detectors face a competitor on 5.

| Archive | All comparisons | Isolated at primary hit | At incidence prediction among isolated |
| --- | ---: | ---: | ---: |
| Opening shifts | 6,048 | 6,048 | 6,022 |
| Later panel, including two opening controls | 336 | 150 | 150 |
| Repeat | 210 | 120 | 120 |

The [output](further.json) retains all 42 loops per intervention.
Each row includes the first nonidentical time, three threshold
times, isolation at each hit and earliest competitor. A missing
time is −1. The listed gain coordinates are zero-based indices for
the first eight writes. The cone check uses the entire matched
record. Run from the repository root.

~~~sh
python -B -m model.candidate_laws.unison_latch.light.windows.further
python -B -m pytest -q model/candidate_laws/unison_latch/light/windows/test_further.py
~~~

## Scope of the timing inference

Under direct propagation, common scale history, prompt detection
and one launch shared by the two receivers of each pulse, the
difference of their paths bounds the available optical time.
The U arrival at 2 and C silence through 4 constrain the first
window. The U arrival at 4 and C silence through 6 constrain the
second. A B arrival by 6 from a launch no earlier than 2 tests
the sum. Each window uses its own common emission time. Unknown
receiver-dependent delays or subthreshold first arrivals could
invalidate the bounds. The observed incidence propagation itself
still explains the leading changes. These data alone do not select
interior flight, three spatial dimensions or a gravity source.
