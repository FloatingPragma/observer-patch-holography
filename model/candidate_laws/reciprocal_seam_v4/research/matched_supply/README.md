# When do motion and storage give the same price?

**On this guide the two prices agree exactly when the two tip costs
match.** A charge can have a zero storage price and a positive price
inferred from motion. The observers can tell which happened.
R can even predict the cost that B will measure separately.

On the [joined guide](JOINED.md) one whole transfer leaves an
extra lower on one side and a vacancy on the other. Each observer
uses only local click rates and the neutral calibration to infer
its own kinetic price. At zero bias they give .0405537 to
.0405702 and .0405543 to .0405708. A separate [measurement of
work](JOINED_READINGS.md) supports both readings. At unequal
settings half the measured pair price misses both individual
work intervals. The two local fits predict all 80 reversal
signals with the bridge open for comparison.

With the bridge held, the [middle counter](ARRIVAL.md) predicts
when the far receiver will see at least 99% of the excess.
At zero field it picks count 308. The far receiver gets 99.35%
and measures .039955 to .041216 phase units per excess lower.
At field +1 the prediction excludes 99% at every integer count
through 1,024.

On the [alternative branch](../balanced_tip/README.md) the zero-field
forecast survives a change of all six biases through one port at
each receiver. A separate exterior colour reads the signed charge.
Changing the port breaks the prediction.

This is a finite result for a charged mode of the [open guide](../open_guide/README.md)
with a different supply. It excludes using an untested equality
of storage and motion to weigh a physical electron. The laboratory
scale, independent particle identification and OpenWave row 02
remain open.

## What did the observers measure?

A and B can each attach a local supply that cancels the field cost of
a tip transfer. R compares the same paid lower in a uniform and an
opposed preparation at the two A contacts. In the table the initial
outward A field is zero. The measured weak bridge scale k is
.0006375340 to .0006375348. Prices use phase units above storage at R.

| Supply on tips | R, uniform return m | R, price inferred from motion | Comparison |
| --- | ---: | ---: | --- |
| Neither | .04056219 to .04056221 | .040506 to .040618 | Agree |
| B alone | .04056219 to .04056221 | .020281 to .020310 | Motion gives less |
| A alone | Within .000000002 of zero | .020281 to .020310 | Motion gives more |
| Both | Within .000000002 of zero | Opposite lines at ±k | Zero gap |

The motion column inverts the balanced dispersion from the measured
increment. Where it disagrees with storage the inversion fails as an
estimate of m. The two one-sided results overlap at this resolution.
A repeat at field −1 gives the same ordering. Equality for matched
costs and strict disagreement for unequal costs follow from the
[finite argument](DISPERSION.md) for all g,k > 0 in the stated class.

* **1 · Substrate.** A [moving lower on a separate tree](SUPPLY.md)
  pays each changed backbone field. The local generator uses signed
  exchanges and their matched electric writes. All 32,604 transfers
  of the four-receiver comparison reproduce the earlier amplitudes
  when the tips lack supplies. Its backbone needs 135 additional
  holders, plus the separate source apparatus.
* **2a · Observer measurements.** R reads the returning charge against
  a parked lower. A and B count terminal occupations on blank and
  loaded trials. B also measures the relative phase of two positions
  on a fresh preparation. The [instruments](RECORDS.md) specify the
  calibrations, copy counts and uncertainty.
* **2b · Shared records.** The receivers match trial identifiers,
  chosen comparisons, reciprocal electric readings, local counts
  since release and terminal outcomes. All 6,400 [occupation forecasts](forecast.py)
  pass over the 32 tip arrangements and two fields. All eleven
  [forecasts from R alone](remote_plan.py) agree with the
  [separate B comparison](remote.py) using the common neutral
  calibration. B's field setting and supply choice are absent
  from the inverse.

**The physical distinction is measurable even without a mass fit.**
At count 256 on the three-receiver guide with field zero, adding
supplies only at B changes the loaded A₁ home probability from
.13026 to .51751. The donor's uniform price stays fixed.

## Replay

Run from the root with the model test environment.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.matched_supply
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.matched_supply
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/matched_supply/Reading.lean
```

The [replay](__main__.py) emits calibration and detector counts, source
branches, wire costs and changes of law. [Lean](Reading.lean) checks
the payment and polynomial identities. The spectral ordering and
count bounds use the arguments in this package.
