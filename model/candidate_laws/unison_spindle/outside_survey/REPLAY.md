# Repeat the exterior comparison

## 1 · Settlements and clocks

Use [the complete archive](../seal_survey/REPLAY.md) with
`DATA` for the two 48-booking comparisons, `RUN` for the
32 additional settlements and `L3` for the directory containing
`spindle/L3-1804/home.json` and the three other L3 histories.
The earlier 28 and 12 L2 runs have [separate pins](../diamond/README.md#replay).
Eight further complete L2 settlements are [included](../conditional_entropy/sample).
All 176 L2 and four L3 histories are unpulsed random starts of
the unchanged Spindle law, run to consent and delivery. No new
simulations contribute to this test.

| Manifest | SHA-256 |
|---|---|
| [Eight L2 settlements](../conditional_entropy/spindle.json) | `60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee` |
| [Spindle manifest in 20261219-settled-v1](../seal_survey/pins.json) | `92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9` |

Keep each original L3 delivery intact. The [fresh executions](../seal_survey/REPLAY.md#how-far-does-a-fresh-execution-agree)
check the integer history. Late analogue values can differ across
platforms. The [Loom comparison](../seal_survey/REPLAY.md)
at the same bookings gives the same transaction and opening
reports. The exterior comparison alone cannot distinguish the
two laws. The hand forecasts in this experiment use Spindle.

The [archive reader](../reunion_stock/read.py) uses the delivery
checks of the [two-visit experiment](../reunion_stock/REPLAY.md).
Homes 0 and 319 at L2 or 0 and 1279 at L3 verify their receipts
and compare their independently unpacked active reports.
The two encounters are one active write apart on the participants'
records, calibrated to $\pi/(6\log 3)$ modular units under
the reference flow. Only the audit needs the archive identities.
The detector uses neither seeds nor private seal signs.
Selection requires the complete held transaction pattern.
It is a retrospective question after delivery.

## 2a and 2b · Commands

From the repository root use the model environment with NumPy,
SciPy, SymPy, python-flint and pytest. The archive commands
replace derived reports. Run in this order. The tests and the
single clock calculation also work from the checkout alone.

~~~sh
p=model/candidate_laws/unison_spindle
m=model.candidate_laws.unison_spindle.outside_survey
python -m "$m.read" "$DATA" "$RUN" "$L3"
python -m "$m.match" "$DATA" "$RUN" "$L3"
python -m "$m.forecast" "$DATA" "$RUN" "$L3"
python -m "$m.source_test"
python -m "$m.ruler"
python -m "$m.exact"
python -m "$m.ball"
python -m "$m.clock"
python -m model.candidate_laws.unison_spindle.reunion_clock.compare "$DATA" "$RUN" "$L3"
python -m pytest -q "$p/outside_survey" "$p/reunion_clock" "$p/reunion_stock"
(cd Lean && lake env lean "../$p/outside_survey/Outside.lean")
~~~

* [Read](read.py) selects by transactions, checks distinct
  appointments and exposes only the designated differences,
  discrepancy type and partner loads to the detector.
  [Source test](source_test.py) scores the number of disagreements
  when the inside measurement is available to the forecaster.
* [Match](match.py) and [forecast](forecast.py) pair contacts
  within each settlement by the gap in the two possible counts.
  They use different inside disclosures. The [plan](PLAN.md)
  and [follow-ups](MATCH_PLAN.md) distinguish exploratory tests.
  Retain all single-sphere results beside the pools.
* [Ruler](ruler.py), [exact check](exact.py) and [matched ball](ball.py)
  compute conditional predictions and statistical geometries.
  Enumerating the possible reports checks a probability law.
  Only the delivered reports enter the observed frequencies.
* [Clock](clock.py) uses one [included settlement](../conditional_entropy/sample/spindle/records/L2-826093)
  for an interval calculation. The [return experiment](../reunion_clock/README.md)
  checks the observed signs across the archive. The [tests](test_outside.py)
  independently check the readings and the forecasts.
  [Lean](Outside.lean) verifies four algebraic implications.
  The data, metric construction and physical hypotheses are separate.
