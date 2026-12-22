# Can each active close count for the same spacetime volume?

**2b · For the contact and corner order on one settled Shuttle
sphere, all 20 comparisons rule out a uniform count of flat
3+1D diamond volumes at 20% relative error.** Even the least
restrictive comparison needs more than 28.6%. The result concerns
a proposed clock and event measure. The dimension of an observer's
effective spacetime remains open.

[Plan](PLAN.md) · [Readers](count.py) · [All counts](summary.json) ·
[Checks](test_count.py)

## Which events do the observers compare?

Receivers 0 and 1279 read their own sealed packets from [L3
818010](../circulation/level3_repeat/receipts.json), with 514 active
writes and seals at 562 and 558 respectively. One reader follows
parallel groups of meetings and the other matches one appointment
at a time. All counts agree. This is one history.

At homes 0, 654, 572, 1204 and 1019 take three closes A, B, C
at local active labels 100−k, 100, 100+k, for k in 2, 4, 6, 7.
The origin reference clock counts π/(6 log 3) per active write.
We need only its order. A common label imposes no synchronization.
Each distinct (home, active close) strictly inside an interval
counts once, irrespective of the number of paths. A close inside
AB must be reachable from A and able to reach B. B itself counts
in AC. Contacts, meter values, the global stop test and delivery
writes contribute no additional events.

Follow [the recorded order of contacts](../transit/ORDER.md)
at both ends, allowing a meeting to pass information in either
direction. Also permit a parallel hop from each preceding close
to every current close sharing a corner. That hop cannot continue
inside this write. Compare contacts alone and a separate order
following only a home's own and its three neighbours' previous
versions. These are choices of causal access. A path supplies
no measured light arrival.

## A bound independent of clock offsets

Assume these intervals represent timelike diamonds in a common
flat patch of spacetime dimension d, with volumes proportional
to the d-th powers of the straight timelike separations. In
particular, in 3+1 dimensions the constant is πc³/24. See
[the spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(`thm:source-count-clock`, `prop:source-count-clock-error`) and
[the finite ratio bounds](../../../../Lean/Time/SourceCountClock.lean).
Their count convergence hypothesis needs a separate check on Shuttle.

In the rest frame of AC each subinterval's straight proper time
is at most its coordinate duration. Thus the AC separation is at
least the sum of the two shorter separations, even for an accelerated
home. By the arithmetic–geometric mean inequality,

    V_AC ≥ (V_AB^(1/d) + V_BC^(1/d))^d ≥ 2^d √(V_AB V_BC).

Let x, y, z count AB, BC, AC. If for each count n the corresponding
volume lies within (1 ± p/q) times w n, with a common positive
weight w, then necessarily

    (q+p)² z² ≥ 4^d (q−p)² x y.

All decisions use integers. The tolerance must be at least
(2^d √(xy) − z)/(2^d √(xy) + z) when positive. Passing this weaker
bound establishes neither the full inequality nor an embedding.

## Violations out of 20

| Paths | Spacetime d | Exact | 10% | 20% | Largest layer out of 1,280 |
|---|---:|---:|---:|---:|---:|
| Contacts and corners | 4 | 20 | 20 | 20 | 556 |
| Contacts and corners | 3 | 18 | 5 | 0 | 556 |
| Contacts | 4 | 20 | 20 | 19 | 428 |
| Contacts | 3 | 0 | 0 | 0 | 428 |
| Versions | 4 | 20 | 20 | 20 | 85 |
| Versions | 3 | 20 | 17 | 6 | 85 |

For example, home 0 at closes 93, 100 and 107 gives **300, 303,
2,678** under contacts and corners. Exact 3+1D volumes would need
at least 16√(300 × 303) ≈ 4,824 closes over the full interval.
This is the smallest relative discrepancy bound in the primary
panel. No interval layer reaches all homes. Small counts, screen
size, nonuniform sampling, curved geometry and missing causal
paths could still matter. The tolerances are trial budgets. The
overlapping comparisons carry no independent sampling claim.

A different physical event measure, real signal clock or depth
reading remains possible. This check gives no calibrated spatial
ball, fixed-volume perturbation or gravity measurement.

## Repeat from the repository root

~~~sh
python -m model.candidate_laws.unison_shuttle.diamond_test.count ../runs/shuttle-L3-818010 | cmp - model/candidate_laws/unison_shuttle/diamond_test/summary.json
python -m pytest -q model/candidate_laws/unison_shuttle/diamond_test
~~~

The first command checks both deliveries against the pinned manifest
and receipts, then checks the saved result. The second needs only
the small files here. It checks the exact inertial boundary, a
one-count change across it and the saved decisions.
