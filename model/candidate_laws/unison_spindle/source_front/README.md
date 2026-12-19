# How far can a receiver recognise the launch from its first report?

**At least two steps in a single-settlement test.** On 128 Level 2
preparations receivers use the first report to forecast the
readings for two possible launches. Electrical readings at
least two steps away identify the correct launch in 117
cases by the smaller prediction error. Loop readings give 97. Both
results clear the planned threshold. Neither instrument clears
it at three steps on this question.

**A different test resolves a change at three steps.** Compare
pairs of launches and combine the responses across starts.
The electrical close first resolves the change at cut seven,
the loop at cut eight. Both leave four steps open. A single
waveform with a different gain and offset at every detector
fails even among electrical detectors at one exact distance.
These steps count adjacencies on the recovered surface. The
final law remains open.

[First plan](PLAN.md) · [Within one distance](DISTANCE_PLAN.md)
· [Sensitivity plan](TIMING_PLAN.md) · [Derivation](METHOD.md)
· [Decisions](decisions.csv) · [All intervals and bounds](results.json)
· [Tests](test_front.py)

## 1 · What is changed?

For each start, observers 0 and 319 receive the settled
records of the entire sphere. The experimenter supplies
two preparations. The second reverses a compact group of
first opening differences, preserving their relative signs.
The receivers infer the launch from delivered records. The
test grants them no control over another observer’s openings.
Use all contacts whose incident rings are within four steps
of ring zero and whose entering total is even at the first
appointment. There are 63 to 107 changes per start,
10,472 altogether. A larger source can be easier to detect
than a single changed comparison.

Both orientations run to consent on [Spindle](../README.md)
and [Loom](../../unison_loom/README.md), 512 full settlements.
The changed openings leave every transfer and stop unchanged.
Each start has at least 15 reports. The [Collider driver](launch.mjs)
reruns the law and checks every output file byte for byte.
The [reader](study.py) checks the two deliveries and the
identical field records across laws. Each law gives the
results below. Matched copies count once.

## 2a · What reaches a distant detector?

Give the two receivers the appointment chart, first words
and first opening contrasts with one common sign hidden.
The forecasts for both signs replace later transfers by their means
in an unstopped continuation. The experiment scores them
against actual readings of the full law. A separate
calculation discloses every later transfer. Both calculations
withhold the detector readings. Two implementations of the forecasts
agree within $9\times10^{-12}$. The first two post-launch
loop magnitudes agree between the two drives to within
$1.1\times10^{-14}$ for fixed orientation. This is a
check on conditional means.

### One ordinary settlement

Each cell gives the number of correct choices out of 128.
The electrical reading averages a close with the following
opening mean. The early control compares the last forecast
with the first reading where a change cannot arrive.

| Detectors and cuts | Electric | Loop |
| --- | ---: | ---: |
| Distance 1, first cut | **124** | 80 |
| Distance 2 or more, all 14 cuts | **117** | **97** |
| Distance 3 or more, all 14 cuts | 82 | 83 |
| Distance 4 or more, all 14 cuts | 66 | 75 |
| Early control, distance 2 or more | 70 | 60 |

Bold counts clear $0.01/26$ in a one-sided fair-coin test.
The three-step loop count has tail 0.000498, above the
0.000385 limit. The earlier [single comparison](../surface_memory/OPENING.md)
uses a different launch. This experiment also differs from
the [Level 6 surveys](https://github.com/muellerberndt/universes/blob/4d7f9cb3c7194d64eaf129aea01391a0e02d1438/LOCATION.md)
in size, source and detector.

### Two launches with independent detector noise

Each column below gives a simultaneous lower bound on
the number of starts requiring at least the stated number
of temporal directions. A zero leaves the simpler explanation
open. Allow different profiles on every start. Each detector
can have any signed gain and constant offset. The electrical
test uses only closes. The [determinant test](METHOD.md)
compares the two launch orientations after subtracting their
common background.

| Distances compared | Directions | Electric from opening | Loop from opening | Electric given transfers | Loop given transfers |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 and 2 or more | 2 | 58 | 4 | 117 | 117 |
| 1 and 3 or more | 2 | 16 | 0 | 100 | 110 |
| 1, 2 and 3 or more | 3 | 0 | 0 | 86 | 81 |
| 1, 2, 3 and 4 or more | 4 | 0 | 0 | 0 | 11 |

The next test permits even a different time profile for
each distance. Each entry gives the lower counts for **two,
three and four** directions in that order, using only
detectors at the named distance. This family splits 0.01
among 36 count bounds and 36 signal size bounds.

| Exact distance | Electric from opening | Loop from opening | Electric given transfers | Loop given transfers |
| --- | ---: | ---: | ---: | ---: |
| 1 | 105, 89, 30 | 50, 0, 0 | 116, 116, 116 | 116, 112, 108 |
| 2 | 32, 0, 0 | 0, 0, 0 | 112, 65, 13 | 112, 101, 76 |
| 3 | 0, 0, 0 | 0, 0, 0 | 73, 0, 0 | 92, 20, 0 |

For example, at distance one the first-report electrical
forecast scores 120 of 128 signs for the third direction.
Even one separate waveform per orientation allows at most
two directions in their difference. The mean distance from
that class is at least 2.13 in the combined meter units of
one start. Multiple paths, the spread of the launch and
detector-specific delays can also produce this variation.

## 2b · What can both receivers use as a clock?

Each cut pairs the close at report $r$ with the loop at
report $r+1$. The table shows the first cut at which the
paired projection excludes zero over the panel. Every
interval uses the first forecast direction and a simultaneous
half-width of 3.9181 standard errors rounded up. Power gives
the best chance of detecting the specified change **at the
first possible cut**, using even the disclosed direction at
the same one-sided size. It uses only these paired differences.

| Distance | First possible cut | First resolved electric | First resolved loop | Electric power | Loop power |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 | >99.9% | 73.5% |
| 2 | 2 | 3 | 4 | 0.976% | 0.044% |
| 3 | 3 | 7 | 8 | 0.010% | 0.0064% |
| 4 | 4 | None | None | 0.0050% | 0.0047% |

The early measurements can miss the signal. At distance
three the loop clears the limit only at cut eight. At
distance four the first-report direction never clears it,
even though by cut 12 the ideal test with later transfers
has over 99% power on both meters.

**Can one calibration correct the forecast?** All 100
intervals contain the corresponding projected response
computed with the actual transfers. The forecast using
mean transfers overshoots 57 upper limits. As a follow-up
use the same simultaneous intervals to bound a common
multiplier of this forecast. At electrical distance one
cut one requires a gain above 0.886 and cut 14 requires
one below 0.416. At distance two cut five requires a gain
above 0.698 and cut 14 one below 0.326. No constant gain
works even if it can change with distance. This excludes
that calibration of the mean-transfer approximation.

The two receivers agree on the reports and their order.
An effective surface field provides several temporal
directions. Their number supplies no spatial dimension.
Neither the first resolved cut nor the load-preserving
change identifies a free clock rate, a proper distance or
a gravitational source. The missing comparison is a timed
return along an identified path, with an independent test
of the clock during the change.

## Replay

Use a clean checkout of the [Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the revision in [the results](results.json) as `$LDC`.
Use a fresh output directory. The panel digest binds the
two manifests for both orientations of every start, including
the file and delivery receipts. The preparation exchanges
the selected first draws and uses stream 979 for fresh loop
and closing errors in the opposite orientation. It retains
the ordinary stream for all later openings. The seeds label
runs and never enter a prediction.

~~~sh
p=model.candidate_laws.unison_spindle.source_front
python -B -m "$p.panel" temp/front "$LDC" --workers 4
python -B -m "$p.study" temp/front --workers 4 --table temp/decisions.csv --out temp/results.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/source_front
lean model/candidate_laws/unison_spindle/source_front/Profiles.lean
~~~
