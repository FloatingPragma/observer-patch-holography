# Which stations must share a calibration?

**Each station can have its own gain.** On 96 new settings
the receivers recovered the order in all eight unequal
comparisons using the direction of each impulse separately.
This comparison assumes a stable gain at each station across
preparations. With a separate gain per station **and**
preparation the same reader resolved none. These results
concern a common relative exposure inferred from repeated
measurements. They do not give an individual clock reading
on each run.

## 1 · Substrate

The [repeat design](REPEATS.md) uses 96 new Level 2 settings.
Run both the reference Unison Spindle and the matched Unison Loom
control through settlement. The final law has not been found.
All 192 settlements passed byte replay. Each receiver, home 0
or 319, recovered the same active records within a law. Both laws
share the field readings. Count them once. This test uses no
hand outcomes.

The [manifest pins](repeats.json) cover preparations 18500093
through 18595093 by 1000 on the [same Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
The SHA-256 of their ordered digest list in compact JSON is
`ede2132ddcbe8205ec2b59799e8ce4a93e8edad5ee62636444fc44d65c8a8654`. Active histories span 11 to
643 reports. The 4 and 16 design needs 23 reports and admits
89 of 96 settings. The 2 and 8 design needs 13 reports and
admits 95. Each uses 48 disjoint stations per setting. The
equal controls use the same eligible settings as their
unequal counterparts.

## 2a · Observer measurements

The [reader](grouped.py) gets two boundary impulses and a mean
loop force in each interval. It knows which observations come
from the same home or preparation. Neither the number of reports
nor the noise of a mean is supplied. The receiver needs the
single-reading noise calibration. Making the mean still takes
a count at the station.

For each interval the first impulse chooses a unit vector
and the other impulse and force are projected on that vector.
The main choice follows the selecting impulse independently
on each leg. This choice assumes a scalar conversion across
the three contacts. The bisector keeps one axis across the
two intervals, allowing an overall sign reversal. Swap the
electric instruments as a dependent check.

### Why different gains are allowed

Condition on the [measurement settings](DESIGN.md) and selecting
instrument. For pair $i$ and interval $j$ write $X_{ij},Y_{ij}$
for the projected held impulse and mean force. Let $w_{ij}$
bound the noise variance of $Y_{ij}$ by the variance of one
loop reading along the same axis. In a group $G$ of $m$ pairs
assume

$$
 E X_{ij}=g_G r_j E Y_{ij},\qquad r_1=r,\quad r_2=1.
$$

Each group has its own arbitrary real $g_G$. The mean forces
can vary freely. Put $W_G=\max_j\sum_{i\in G} w_{ij}$ and form

$$
 x_j=\frac{\sum_{i\in G}X_{ij}}{\sqrt{6m}},\qquad
 y_j=\frac{\sum_{i\in G}Y_{ij}}{\sqrt{W_G}}.
$$

The same normalization on both intervals gives
$E x_j=g_G\sqrt{W_G/(6m)}\,r_j E y_j$.
Thus $(E x_1)(E y_2)=r(E x_2)(E y_1)$, even at zero
signal. The two electric errors are independent unit Gaussians.
The force error covariance is bounded by the identity. Disjoint
groups use independent errors under the conditional detector
law. The [Gaussian bound](CLOCK.md) therefore applies to the
grouped readings. It needs no estimate of any $g_G$.

The grouping determines which gains can vary.

* **Home** allows each of the 48 stations its own conversion.
  It must stay fixed over the repeated preparations.
* **Preparation** allows a different conversion on each sphere.
  It must hold across the 48 stations within that preparation.
* **Pair** allows a separate conversion at every home in every
  preparation. Only the two intervals must share it.
* **All** requires one conversion for all observations in a split.

These are separate hypotheses. Success on the first two would
still leave open calibration changes across both homes and
preparations at once.

### Scoring

The [plan](REPEATS.md) uses 96 inversions at nominal risk
0.0001 each. For any one grouping, different reader assignments
and placements can use overlapping data. The union bound of
0.0096 for the specified tests requires no independence between
those choices. A surviving value is compatible with the evidence
at this resolution. It does not establish a unique conversion.

### New settings

A correct decision requires the entire nonempty set on the
correct side of one. Each cell gives the number of successes
out of four, using both orders and both assignments of electric
instruments. These are dependent comparisons. Undecided
comparisons count as misses.

| Selecting direction | Reports | Per home | Per preparation | Per pair | One gain |
| --- | --- | --- | --- | --- | --- |
| Each interval | 4 and 16 | 4 | 4 | 0 | 4 |
| Each interval | 2 and 8 | 4 | 3 | 0 | 4 |
| Bisector | 4 and 16 | 4 | 3 | 0 | 4 |
| Bisector | 2 and 8 | 3 | 3 | 0 | 4 |

The main comparison uses a direction chosen separately for
each interval and one gain per home. For 4 then 16 both
assignments put the earlier to later ratio below 0.831. For
16 then 4 both put it above 1.208. On the 2 and 8 design the
corresponding bounds are below 0.822 and above 1.041.
The result distinguishes the order. The intervals are too
wide to single out a factor of four.

The same gain per home with a bisector misses 8 then 2 when
the opening instrument scores. The lower endpoint is 0.9710.
With one gain per preparation the misses are 16 then 4 on the
bisector and 8 then 2 on both directions, all with the closing
instrument scoring. Allowing a different gain for every pair
leaves all 16 orders open. There are no wrong directions.

All 32 equal controls remain unresolved. All 96 outer sets
include the ratios predicted by one contribution per report.
The author reports a separate extraction of the same
deliveries and a direct calculation of the Gaussian factors.
The largest reported difference in log evidence at equality
was below $5\times10^{-14}$. The [replay](#reproduce) uses
[grouped.py](grouped.py). The second implementation is
outside this repository.

The [tests](test_grouped.py) include an artificial control
in which pooling observations at different sensitivities
gives a spurious direction. Separating the gains removes it.

### Earlier 128 settings

The [earlier calculations](grouped.json) used the same
[preparations](panel.json) as the [absolute experiment](README.md).
They motivated the new prediction. Each entry below gives the
number of correct orders out of four on 4 and 16 followed by
the number out of four on 2 and 8. The four choices use either
order and either impulse instrument for selection.

| Axis | Gain per home | Per preparation | Per pair | One gain |
| --- | --- | --- | --- | --- |
| Own direction on each interval | 4, 4 | 4, 4 | 1, 0 | 4, 4 |
| Bisector | 4, 4 | 4, 4 | 0, 0 | 4, 4 |
| Selected contact | 4, 4 | 4, 1 | 0, 0 | 4, 4 |
| Fixed first contact | 1, 0 | 1, 0 | 0, 0 | 1, 0 |

All 64 equal controls were undecided. All 192 sets retained
the corresponding ratios of local report counts. The one
success for a separate gain per pair used the 4 then 16
order, with the opening reader selecting. This direction was
added after the original comparisons.

## 2b · Shared geometry

The two receivers can check the same local orderings. Giving
each station a distinct sensitivity tests whether those
orderings require a shared gain. It cannot synchronize the
stations. In particular a time conversion $s_h$ at home $h$
can multiply both durations there while the response rate
and angular frequency at that home divide by $s_h$. This
leaves both impulse totals and free angles unchanged.
Agreement on local order allows these different conversions.

A geometric clock test would have to constrain those rates
on the same events, for instance with portable clocks and a
return signal with a measured relay delay. The surface balance
already predicts one contribution per local report. This
experiment does not distinguish it from a proper clock running
at a constant rate per report.

## Reproduce

Use the [same clean Collider](README.md#replay) and the original
panel for the development calculation. The second panel uses
its own directory and pins. Each reader verifies the active
deliveries to 0 and 319.

```sh
p=model.candidate_laws.unison_spindle.local_exposure
python -B -m "$p.grouped" temp/local-exposure --development --workers 4 --out temp/grouped.json
python -B -m "$p.panel" temp/local-repeat "$LDC" --repeat --workers 4
python -B -m "$p.grouped" temp/local-repeat --workers 4 --out temp/repeat-results.json
```

Compare [development](grouped.json) and [repeat](repeat_results.json)
separately. Each entry gives the outer set for the earlier response
divided by the later one, the decision and the log evidence against
equality. The hidden ratio is 1/4 for `first`, 4 for `last` and
1 for `equal` if each report contributes equally. A null upper
endpoint permits unbounded ratios. Use a floating point tolerance
for the log evidence.
