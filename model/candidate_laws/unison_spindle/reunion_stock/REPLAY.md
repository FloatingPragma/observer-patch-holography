# Repeat the two-visit experiment

## 1 · Preparations and custody

Use the [seal survey's pinned L2 and L3 files](../seal_survey/REPLAY.md)
with the three paths `DATA`, `RUN` and `L3` specified there.
The motion test opens the 176 Spindle L2 histories and the four
Spindle L3 settlements of `20261219-settled-v1`. No new simulation
or substituted law is used. All histories were run through consent
and final delivery from the registered random starts. The
eight matched L2 histories in the [included sample](../conditional_entropy/sample)
have separate full NumPy replays. For L3, keep the original files
together. Full integer histories agree on local replay and later
floating reports can diverge across platforms. See [the local
cross-check](../seal_survey/replay.json). The field inverse uses
only the first three active labels. The count through the stop
and the meter comparison use the entire original deliveries.

Two receivers, 0 and 319 or 0 and 1279, compare the active
reports after independently unpacking them and checking seals.
They use matching origin labels and the reference calibration
of $\pi/(6\log 3)$ modular units per active write. The two
meetings are one label apart on each participant's own records.
Neither receipt delay nor a global scheduler is used as travel
time. No sign read at a private seal enters.

## 2a and 2b · Readers and bounds

Run with the repository model environment, including SciPy,
NumPy, python-flint and pytest. The following commands replace
the derived reports. Full replay requires the archive paths.
The tests also run using the checkout alone.

~~~sh
m=model.candidate_laws.unison_spindle.reunion_stock
p=model/candidate_laws/unison_spindle/reunion_stock
python -m "$m.read" "$DATA" "$RUN" "$L3"
python -m "$m.meter" "$DATA" "$RUN" "$L3"
python -m "$m.response" "$DATA" "$RUN" "$L3"
python -m "$m.interval" "$DATA" "$RUN" "$L3"
python -m "$m.moments" "$DATA" "$RUN" "$L3"
python -m "$m.resolution" "$DATA" "$RUN" "$L3"
python -m pytest -q "$p"
(cd Lean && lake env lean "../$p/Response.lean")
~~~

* [Read](read.py) checks both endpoint reports, every winner
  and the archive population. [Meter](meter.py) counts the
  local completions separately and predicts the meter without
  using the selected location. The [plans](PLAN.md) and
  [follow-up](CUBIC_PLAN.md) are committed with the results.
  Statistical thresholds apply within each exploratory family.
* [Response](response.py) uses the actual settings for
  conditional predictions. Reversals are calculations of
  derivatives, never additional measurements. [Interval](interval.py)
  uses the [frozen finite projection](calibration.json) for
  those derivatives, checking its angular subspaces against
  the rebuilt calibration. The files keep only the rows needed
  for the selected choices. Alternative eigensolver bases
  within an angular multiplet can change individual coordinates.
* [Moments](moments.py) checks polynomial independence with
  interval row sums. [Resolution](resolution.py) passes a
  redacted input to the field reader. It contains the layout,
  first contrast, first transfers, second transfers with the
  selected entries set from their incoming side alone, the
  selected edge indices, discrepancy signs, like-partner
  differences, paired electric measurements and, at L3, the
  following loop measurements. The actual intermediate
  locations, the private journals and the other analogue
  readings are absent. Removing these inputs left the complete
  [report](resolution.json) identical byte for byte in all five
  cases. The one-reading estimate can be numerically unstable
  and is reported with a noise bound.
* [Tests](test_reunion.py) reopen the included L2-826093 files,
  check the alternate sign implications using both orders of
  the original load pass and sum over the complete conditional
  support at the second cut. This finite sum checks a probability
  identity. Only the actual settled word is counted as measured.
  [Lean](Response.lean) checks the finite sign count, matrix
  cancellation, residual and coefficient identities and applies
  the two-stock theorem to the [finite error bound](AREA.md).
  The data checks, the probability argument and the physical
  assumptions about the region are separate.
