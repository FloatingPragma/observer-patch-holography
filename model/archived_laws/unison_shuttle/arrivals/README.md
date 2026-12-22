# Does the last step of a returning charge fix its energy?

**A charge can return with the same one-write incoming displacement
and a freshly reset hand after delivering positive work.** The
Shuttle result clears five detector standard errors at both
prices on the sum over eight quiet L2 settlements. No individual
Shuttle settlement reaches that threshold on this selection.
The measurement leaves open who paid the cost.

[Plan](PLAN.md) · [Reader](read.py) · [All results](work.json) ·
[Checks](test_arrivals.py) · [Deliveries](../records.py)

## 1 · Match motion without assuming rest

Homes 0 and 319 compare their sealed deliveries. Follow a vacancy
or double [through single loads](../cycles/paths.py) until its
first encounter with another discrepancy. Mark a write only
when this track makes exactly one hop $a\to b$ during the entire
write. Check all earlier slots at $a$ and all later slots at $b$
on the same track. Both homes report a hand sign. The
[read](../../unison_weave/law.py#L69) prepares the same hand
after either outcome.

On the first repeated directed arrival, price the moves after
the initial mark through the second. Clear the marks and keep
the last one. Use only endpoints before the final active write.
Every selected move counts once. One local write uses modular
interval $\pi/(6\log 3)$ on the reference. In any fixed chart,
the backward displacement per write agrees at both ends.
Sub-write durations, acceleration, instantaneous velocity and
proper length remain open.

## 2a · Work delivered to the field

The [two prices](../cycles/METHOD.md) use every recorded current
for the electric balance. The joint estimate combines opening
averages, the terminal close and loop reports. No earlier close
enters the instrument. The errors below are one conditional
detector standard error. The two prices share measurements.
The laws share starts.

| Law and selection | Trips | Moves | Joint first | Joint midpoint | Own term |
|---|---:|---:|---:|---:|---:|
| Shuttle, repeated arrival | 167 | 1,133 | 18.45 ± 3.22 | 24.04 ± 2.72 | 29.25 |
| Spindle, repeated arrival | 136 | 957 | 33.46 ± 3.18 | 35.92 ± 2.77 | 34.58 |
| Shuttle, matched signs and slots | 26 | 239 | 7.70 ± 1.59 | 9.10 ± 1.39 | 9.42 |
| Spindle, matched signs and slots | 62 | 535 | 23.11 ± 2.43 | 24.41 ± 2.12 | 19.08 |
| Shuttle, retrace | 131 | 492 | −0.58 ± 1.63 | 4.30 ± 1.20 | 0 |
| Shuttle, circulation | 18 | 244 | 10.45 ± 1.76 | 10.03 ± 1.56 | 12.33 |
| Shuttle, shared edges | 18 | 397 | 8.58 ± 2.15 | 9.72 ± 1.88 | 16.92 |

The matched test also excludes any other change of load at
either endpoint home on either arrival write. It selects trips
afresh and overlaps the primary test. The direct electric
estimate on all Shuttle arrivals is 28.58 ± 9.72 and
38.78 ± 5.90. The gradient contributes −0.013. On L2-119093
alone the 38 primary arrivals give joint midpoint 6.91 ± 1.42.

## 2b · What could have paid?

The last three rows partition the primary Shuttle trips.
Separate any trip with another transfer on its edges between
the marks. The remaining trips either retrace every net edge
gain or leave a circulation. This separation of the two
alternatives to retracing is exploratory. Even without a
competing transfer on those edges the circulation group gives
positive work. Earlier fields and changes elsewhere still matter.

For each trip write $F_t$ for its signed edge gains. In either
price the part from those gains alone is exactly

$$
\sum_t F_t\cdot(2\sum_{s<t}F_s+F_t)/12
=\|\sum_t F_t\|^2/12 .
$$

The table sums this term trip by trip. The unshared circuits
are compatible with this cost alone. On the retraces it vanishes
and the entering electric level cancels. Summing only the
measured loop kicks gives −2.38 ± 2.29 and 2.79 ± 1.93 there.
Neither clears the threshold.

If the charge alone pays this work, with no other exchanges,
an energy determined by sign, home, incoming one-write
displacement and reset hand would predict zero. The primary
comparison challenges that combination of assumptions. It
neither establishes an exact conservation law for either
price nor excludes a stored field contribution, an external
drive or energy depending on a longer history. A conserved
stress for the [gravity implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L33)
remains open.

## Replay from the repository root

~~~sh
python -m model.candidate_laws.unison_shuttle.arrivals.read
python -m pytest -q model/candidate_laws/unison_shuttle/arrivals
~~~
