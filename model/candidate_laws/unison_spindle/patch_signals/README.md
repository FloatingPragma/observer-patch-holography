# Can a single distant reading identify the sign and the mark?

**Yes, with a shared early calibration.** On 317 eligible
Level 2 settings, a single later reading recovers the opening
sign in 814 of 1,268 queries toward home 160 and 800 in the
reverse direction. Both beat the best use of the same receiving
instruments through mark 20 under the stated noise law.
The mark is hidden too. The receivers identify it in 1,107
and 1,096 queries.

The Unison Spindle reference and the Unison Loom control
give one common surface field per setting. The final law has
not been found. The test uses delivered records. A live
reply, physical travel time and depth remain open.

[Plan](PLAN.md) · [Derivation](METHOD.md) · [Counts and scores](findings.json)

## 1 · Substrate

Use full settlements at the [pinned Collider revision](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
On each law homes 0, 160 and 319 receive the same active
history. The [reader](records.py) checks the files and the
original receipts at 0 and 319. It reads the seal at 160
separately. Each `home160_sha256` covers the map from booking
to both additional receipts in compact sorted JSON.
Both laws agree on all transfers, field readings and hand
firing masks. No hand outcomes enter.

* The clock comparison uses the [128 pairs](../local_exposure/panel.json)
  and [96 repeats](../local_exposure/repeats.json) of the
  exposure experiment. Each list gives the SHA-256 of every
  paired manifest.
* The signal comparison reuses the [return survey](../field_return/PANEL.md).
  Its [eight manifest hashes](../field_return/study.json)
  cover four blocks of 192 paired starts. Use indices modulo
  eight within each block, starting at zero. Index 0 informs
  selection, 1 through 3 supply a first check and 4 through 7
  supply the replication. Other questions use this archive.
  The replication plan at `8ae53bf52` precedes its scoring.

Homes 0 and 160 use patches centred on corners 0 and 3.
Each patch has
16 corners and 35 internal contacts. The centres are twelve
graph steps apart. These are addresses without a length scale.

## 2a · Observer measurements and effective quantum fields

At the source, reverse together the first contrasts at
internal contacts with even incoming total. This leaves
all transfers and the stop invariant. Keep the two possible
openings and hide which one occurred. The receiver knows
the first contrasts elsewhere, the relative signs and
magnitudes at the source, the appointment order, loads
and transfers through mark 20 across the sphere.

Forecast both assignments by averaging subsequent loads.
Present one receiving panel of loop and electric openings
at an unknown mark among 25, 27, 29 and 31. Score each
separately. The four readings share one sign, so average
their scores within a start before taking logs. There are
no ties. The joint choice maximizes the weight of the pair.
The separate choices use marginal weights.

| Sample | Toward | Sign | Mark | Joint | Queries | Sign log score |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Selection | 160 | 206 | 285 | 179 | 332 | 3.80 |
| Selection | 0 | 205 | 287 | 186 | 332 | 5.90 |
| First check | 160 | 609 | 864 | 540 | 988 | 13.41 |
| First check | 0 | 632 | 865 | 561 | 988 | 14.54 |
| Replication | 160 | 814 | 1,107 | 721 | 1,268 | 20.78 |
| Replication | 0 | 800 | 1,096 | 702 | 1,268 | 17.60 |

Of 96, 288 and 384 starts respectively, 13, 41 and 67 stop
before 31. All other starts have a launch in both directions.
No replacements enter. The [receipt](findings.json) lists
the short runs, counts in mark order and ties in sign, mark
and joint order. Crossing forecasts to the next eligible
start gives 627 and 610 sign hits, 306 and 302 mark hits
in the replication. All four crossed log scores are negative.

### Does the later panel carry more sign information?

Give an early reader both exact means and every target panel
through 20. Under independent Gaussian errors of variance
three, the best early sign accuracy averages 52.22% toward
160 and 52.15% toward 0 in the replication. Later accuracies
are 64.20% and 63.09%. The simultaneous lower advantages
are 1.93 and 0.90 percentage points. The mark log scores
are 323.76 and 318.01. Both sign and both mark log scores
exceed log(600). Both lower advantages are positive.
The [six tests](METHOD.md#what-do-the-scores-test) allow
0.01 family error on independent replication starts.

The selection sample misses even this sign threshold in
both directions. The first check gives lower advantages
of −1.92 and 0.38 points. Keep those comparisons separate.
These results do not establish an asymmetry. The two
directions reuse the same settlements.

## 2b · Emergent consensus universe

### Can they also match marks with disjoint inputs?

In a separate exploratory comparison give each observer
only its local first contrasts, two local sets of gains
and one panel of loop readings. The two sets of contributing
homes are disjoint. Both observers know the start, the
instrument and that the panel is from mark three or four.
Allow every possible final circulation. Match the questions
by mark only after making the calls.

| Starts | Queries | Home 0 right | Home 160 right | Both right | Both wrong | Crossed agreement |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 256 | 216 | 219 | 188 | 9 | 67 |
| 96 | 192 | 172 | 170 | 153 | 3 | 36 |

The observers agree on 353 of 448 questions, including 12
shared errors. Pairing opposite marks gives 103 agreements.
The [margin bound](METHOD.md#a-clock-with-the-last-gain-hidden)
averages at most 20.04% error for each home and sample
under the nominal detector. Assuming zero last gain and
choosing the nearer forecast does better on these records,
with both right in 396 questions. That rule lacks the
same worst case calculation.

The signal experiment needs a much wider calibration than
these clocks. A surface response explains both experiments.
A clocked return needs an independently identified reply
and a measured interval at the receiving home. Neither
measurement here determines proper time, gravity or mass.

## Replay

Set `LDC` to a clean checkout of the linked Collider.
From the repository root use one BLAS thread, the
[pinned packages](../../../../requirements.txt) and fresh
destinations. Omit the three generation commands to reuse
existing archives. The [study](study.py) checks the pins,
uses the two [independent traversals](audit.py) and writes
the combined receipt. Compare counts and digests exactly
and allow for rounding in the scores.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.field_return.panel" temp/returns "$LDC" --workers 4
python -B -m "$p.local_exposure.panel" temp/initial "$LDC" --workers 4
python -B -m "$p.local_exposure.panel" temp/repeat "$LDC" --repeat --workers 4
python -B -m "$p.patch_signals.study" temp/returns temp/initial temp/repeat --workers 4 --out temp/findings.json
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/patch_signals
~~~
