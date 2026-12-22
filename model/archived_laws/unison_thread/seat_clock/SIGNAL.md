# Can the moving path actually affect receiver 0?

**Yes, on a matched background.** In the L3-1973001 experiment
both fresh local measurements identify the corresponding setting
by more than eleven error units over the common window. The
appointment comparison used in the [clock test](README.md)
has a deadline of 28. The tested detector has exactly the same
template in both settings through that deadline.

[Support plan](SUPPORT_PLAN.md) · [Intervention plan](PULSE_PLAN.md)
· [Four settlements](pulse_view/manifest.json) · [Local readings](signal.json)
· [Reunited hand](../seat_reunion/README.md) · [Replay](REPLAY.md)

## 1 · Which changes are possible?

Before the paired run, apply the [conditional support proof](../signal_clock/SUPPORT.md)
to the [four limiting spans](support.json). For a change at A
after t allow arbitrary new offers at all three incident seams
on every write from t+1 to the target close. Bound possible
orders, gains, ring responses, detector inputs and imports
on the delivered background. Keep the other draws fixed by
address. Every test retains a guaranteed vacancy and double
and includes the local control of an immediately exposed peer.
The sign comparison concerns conditional probabilities. The
simulator's sequential draw index can change with a read mask.

| L3 | Hand origin and span | Recorded path into span | Recorded path out |
|---|---|---|---|
| 1963001 | 271, 3–5 | 0 on 2 → 269 on 3 | 266 on 5 → 0 on 8 |
| 1963001 | 969, 9–12 | 0 on 1 → 1053 on 9 | 1076 on 12 → 0 on 19 |
| 1973001 | 1194, 20–22 | 0 on 12 → 543 on 20 | 541 on 22 → 0 on 28 |
| 1973001 | 1194, 19–22 | 0 on 12 → 543 on 19 | 541 on 22 → 0 on 28 |

This instrument excludes a change by the target close in
all seven distinct comparisons. The [reader](support.py)
also excludes a change on the two absent comparisons per row
used to bound the clock (`past_1` and `future_1`). It leaves
two nearby queries on the first span undecided. These are
bounds on one class of operations, not tests of every signal.

## 2a · What happened on the moving path?

In the ordinary settlement the vacancy from 1194 closes at
543 on 20. It transfers to 540 on 21 and goes back through
543 to 541 on 22. At the last appointment of 543 on 21,
with 540 on seam 1796, exchange the two measured offers. In
the altered settlement the last word there changes from 12
to 10. The vacancy stays at 543 until the next write and then
moves directly to 541. In both cases it cancels on 23 and
541 records minus.

The [reunion calculation](../seat_reunion/README.md)
predicts plus probabilities 0.2114 and 0.0657. On the two
calibrated alternatives at equal prior weights that sign
alone gives at most 57.28% average success. Neither the
observed minus answers nor the prediction of a difference
establish a clock delay.

| Arm | Setting | Meters after 21 | Active writes | Strict repairs | Seals at 0 and 1279 |
|---|---|---|---:|---:|---|
| 00 | Ordinary | Training | 652 | 169 | 700 and 696 |
| 01 | Ordinary | Fresh 19730210 | 652 | 169 | 700 and 696 |
| 10 | Exchanged | Training | 311 | 169 | 359 and 355 |
| 11 | Exchanged | Fresh 19730211 | 311 | 169 | 359 and 355 |

These are four [actual executions](pulse.py) through consent,
each repeated in a second legal service order. Within each
setting refresh the independent opening means and loop errors
after 21. Check the complete orders, words, signs, closing
meters and opening winners against training. The paired
settings have the same history through 20. The reference
matches its original full receipt. Each home counts
$\pi/(6\ln 3)$ per active interval on its own modular
reference. No identification with simultaneous proper times
at the two homes enters.

## 2b · First dependence and first usable measurement

The first changed transfer on 21 has a unique source edge.
A changed gain can affect the corresponding closing meter
on that write. Subsequent ring forces can reach other seams
of each affected ring once per write. Include every later
gain difference as another possible source. A forward sweep
and distances to the receiver on this incidence graph both
give 31 as the earliest possible closing response at 0.
Only the launch edge attains this minimum. This is a
support calculation on the two delivered histories.

| Local comparison at 0 | First unequal | Difference above 1e−7 | Above 1e−5 |
|---|---:|---:|---:|
| Closing meter | 31 | 37 | 40 |
| Ring component | 31 | 35 | 39 |
| Opening offer | 32 | 38 | 41 |
| Appointment | 62 | 62 | 62 |
| Load word | 72 | 72 | 72 |
| Hand read mask | 77 | 77 | 77 |

For the held measurement use only **one receiver's local
meters** after 21. At every close take three opening means
and twelve loop components. The [detector](signal.py)
uses neither words nor sign histories, closing meters,
journal hashes or stop times as features. The common window
is fixed from the two training settlements. Let D and M
be the difference and midpoint of the two templates. Score a
single new record Y by $(Y-M)\cdot D/(\sqrt6\|D\|)$.
The [instrument calculation](../signal_clock/DETECT.md)
uses variance three per feature and another three from
common training error. Both scores share the same midpoint.

| Window from 22 through | Fresh ordinary | Fresh exchanged | Both correct beyond five errors |
|---|---:|---:|---|
| 28 | Identical templates | Identical templates | No |
| 61, before the first local appointment change | 0.33 | 1.09 | No |
| 116, first simultaneous crossing in hindsight | −5.31 | 5.04 | Yes |
| 311, planned comparison | −12.48 | 11.18 | Yes |

Even with known conditional means the optimal equal-prior
success through 61 on these features is only 55.78% under
the Gaussian calibration, $\Phi(\|D\|/(2\sqrt3))$.
The comparison through 116 scans overlapping windows.
It cannot time a first optical arrival.

Exchanging two identically distributed independent offers
leaves their joint law unchanged without the matched preparation.
No freely chosen message or generic receiver accuracy follows.
The paired first difference requires access to both histories.
The successful fresh score uses one history and external
training. A range measurement on an ordinary individual
history still needs a source and reply that the observer can
identify there.
