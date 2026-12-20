# Can the receivers read an interval without its report count?

**The impulse and mean force distinguish 4 from 16 and 2 from 8
in either order.** This first experiment uses a shared calibration.
In a [second experiment on 96 new settings](GROUPS.md) each station
can have its own stable gain. Letting that gain change freely at
every preparation leaves the order open on the new settings.
A surface response of one unit per report fits both experiments.

## 1 · Substrate

Homes 0 and 319 receive the active histories from **128 matched
Level 2 preparations**. Each preparation runs the Unison Spindle
reference and the Unison Loom control through settlement and delivery.
The final law has not been found. Both receivers agree on the active
records within each law. The two laws have identical transfers,
electric and loop readings and hand firing masks. Count the common
field once and score the hand signs separately.

The [panel](panel.json) gives the SHA-256 of each paired manifest
in seed order, from 18300093 to 18427093 by 1000. Each manifest
covers the two deliveries per law and the file digests from the
[Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
All 256 settlements passed byte replay. The SHA-256 of the ordered
list of manifest digests in compact JSON is
`20076e23081a7bfb4c3d1104b54a0e866ac0c5826210b4c690497b3adeda254c`.

The [station plan](PLAN.md) was written locally before the first
run and committed during generation. The [relative](COUNT_FREE.md)
and [absolute](CALIBRATION.md) readings with the counts withheld
were designed during generation before scoring. The development
records come from other preparations.

## 2a · Observer measurements

Each receiver uses the same 48 stations with disjoint contacts
and corners. At one station the [two electric instruments](DESIGN.md)
measure impulse from endpoint changes and signed transfers. A third
instrument reports the mean loop force. The station counts to form
that mean. The reader gets the mean and a bound on its noise from
one reading. It gets neither the count nor the intermediate reports.

Leave one report between intervals. Repeat with the order reversed
and with equal lengths at the same total. The longer design needs
23 active reports and includes 120 preparations. Eight ended too
soon. The shorter needs 13 and includes all 128. These are repeated
views of the same records. The comparisons pool stations and
preparations. They do not measure a duration at each home separately.

### Which interval gives the larger reading?

With a common calibration, all eight comparisons of unequal
intervals recover the correct order. Each equal control remains
unresolved. The [absolute reader](exposure.py) aims along the
impulse reported by one electric instrument. It divides the
summed impulse of the other by the summed mean force on that
axis. Each interval is read alone. Both columns below give point
estimates and outer confidence intervals, rounded outwards at
the endpoints. The report counts in the first column are revealed
for scoring.

| Earlier then later | Earlier response | Later response |
| --- | --- | --- |
| 4 then 16 | 3.69 [2.49, 5.41] | 16.79 [9.43, 59.88] |
| 16 then 4 | 16.13 [8.98, 59.52] | 4.27 [3.08, 5.96] |
| 10 then 10 | 10.22 [6.00, 25.07] | 10.09 [5.73, 27.21] |
| 2 then 8 | 2.01 [1.01, 3.24] | 8.01 [5.08, 15.04] |
| 8 then 2 | 7.65 [4.69, 15.14] | 2.10 [1.21, 3.19] |
| 5 then 5 | 4.81 [3.54, 6.67] | 4.86 [3.71, 6.45] |

Here the opening measurement selects the axis. Reversing the
instruments leaves the same decisions. The intervals include
the response of one unit per report in all 24 readings. The
conclusions concern the order. The wide upper limits leave
many other response values possible.

[Derivation and noise checks](CALIBRATION.md) ·
[All readings](results.json) · [Readout without a common gain](CLOCK.md)

### How much calibration does the order require?

Allowing a separate electric correction at every station and
preparation leaves all eight decisions intact at a 1 percent
bound. At 2 percent seven survive, at 5 percent four, and at
10 percent none. All equal controls stay unresolved. This
[sensitivity check](SENSITIVITY.md) follows the main analysis.
It measures tolerance to possible variation. Actual variation
of the meters has yet to be bounded independently.

Now allow an arbitrary common gain for each pair of intervals.
The [reader without counts](blind.py) leaves equal exposure
possible in all 36 comparisons. Even using the report counts
to calibrate the noise of the mean, the [ratio test](EXPOSURE_PLAN.md)
retains both one and four in all 24 sets of possible long to short
ratios. In particular a constant late to early sensitivity of one
works in either placement, including the fixed contact.

Of 104 fixed comparisons, two reject a response inversely
proportional to length. Both use the bisector of the three
contacts on the 4 and 16 design. With the short interval first
the closing instrument gives log evidence 10.72. With the short
interval last the opening instrument gives 12.37. The threshold
is 9.21. All other tested powers survive and no determinant is
exactly zero. The 12 checks of instrument repeatability and
surface balance give two-sided probabilities from 0.0486 to
0.934. None crosses 0.0001.

### What do the hands add?

The [hand comparison](hands.py) uses the delivered controls and
[angles calibrated on earlier preparations](../registration/learned.json).
Keep only hands whose preparation through readout fits inside
an interval. Depending on the interval, 957 to 15,304 signs
cover 7.8 to 41.0 percent of the openings. The cases reuse
signs. Many hands move on the final exchange, and a long interval
can contain several different hands.

* Both laws reject stopped free rotation on each tested interval.
  The smallest log likelihood ratio across the 24 checks is 41.26.
* On the longer intervals the comparison holds the short calibration
  fixed. For both laws all 40 tests of powers other than one
  reject their specified angles. The smallest log ratio is 210.52.
  The eight tests of the native rate all retain it. Extra turns
  and other angles outside this grid remain open.

### Audit

All risks assume the stated conditional detector laws. The
[plan](PLAN.md) allowed for 32 variable-axis inversions. The
listed choices give 16, from two designs, two orders, two axes
and two assignments. Eight fixed-axis inversions bring the total
to 24. Including 104 fixed field tests, 72 sign tests, 36 hidden
ratio tests, 24 absolute readings and 12 noise checks gives 272
comparisons. The union bound at 0.0001 each is 0.0272. This
covers the specified main and supplementary measurements.
The later sensitivity analysis is exploratory.

On eight settings the [direct check](audit.py) rebuilt the
impulses and loop readings with differences below $4\times10^{-15}$
and the sign probabilities within $4\times10^{-13}$. The
[packaged calculation](ratio.py) follows the [interval
construction](EXPOSURE_PLAN.md#what-the-cover-includes).
It uses a compact coordinate to include both limits directly.

The original plan names `EXPOSURE_RANGE.md`, which is absent
from this repository. The author reports a separate check of
the hand and field scores on all 128 settings, using log
ratios for the field comparison. The outer endpoints differed
slightly, with agreement on the fixed decisions
and on whether the sets contain one and four. The author
also reports checking the absolute intervals by a separate
quadratic inversion. The replay below uses the packaged code.

### What else fits?

A constant electric response per report follows from summing the
surface balance. A fixed rotation per opening is built into both
hands. A different duration at each interval can also fit if its
electric and angular rates may compensate. For example, changing
the duration by a factor $s>0$ and dividing both rates by $s$
leaves each product unchanged. An independent restriction on
one rate is needed to distinguish these readings.

## 2b · Shared geometry

The two receivers agree on the active histories. Their copies
of the readings supply one observation of the field. No ranging,
relative motion or change of source here fixes the clock rate.
A test of proper time needs other records on the same events
that separate the surface prediction from the geometric one.
This comparison establishes no gravitational dilation, particle
identity or rest mass.

## Replay

From the repository root set `LDC` to a clean checkout of the
[specified Collider commit](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
Use a fresh output directory for a full replay. On restart
the [generator](panel.py) checks completed paired receipts against
their pins. It needs a clean destination for each new run.
The [study](study.py) reads both deliveries again.

```sh
p=model.candidate_laws.unison_spindle.local_exposure
q=model/candidate_laws/unison_spindle/local_exposure
python -B -m "$p.panel" temp/local-exposure "$LDC" --workers 4
python -B -m "$p.study" temp/local-exposure --workers 4 --out temp/local-exposure-results.json
python -B -m pytest -q -o consider_namespace_packages=true "$q"
lean "$q/ExposureReflection.lean"
lean "$q/ExposureNoise.lean"
```

Compare [results.json](results.json) with the replay. Use tolerances
for floating point scores. `first` and `last` locate the shorter
interval. The absolute and hidden readings use chronological order.
The other ratios put the long interval first. In the equal hand
controls `L` is the later interval. A suffix `close` means the
opening instrument selects and the closing instrument scores.
A null upper endpoint denotes an unbounded interval.
