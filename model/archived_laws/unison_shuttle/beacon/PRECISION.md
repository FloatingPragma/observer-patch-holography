# How long do the conditional forecasts agree?

**One binary64 spacing in one initial difference changes the
late predictions enough for both instruments to distinguish
them.** On L3-1020040 the original arithmetic fits the held
readings. A second implementation using the same input first
exceeds the cumulative agreement budget at label 125 on loops
and 130 on electric openings. The [departure at 562](BEACON_PLAN.md)
lies far beyond those labels.

[Plan](PRECISION_PLAN.md) · [All scores and per-label gaps](precision.json)
· [Reader](precision.py) · [Checks](test_precision.py) ·
[Decoder](drive.py)

## 1 · One measured trajectory

Receiver 0 uses the [complete L3 delivery](../transit/README.md)
at its seal. For each origin use active labels 1 through 750,
one reference interval $\pi/(6\log 3)$ per label. Each predictor
starts with the geometry and first opening differences. At
label $t$ it has the measured gains through $t-1$. It receives
no updated loop reading, opening mean, closing meter or simulator
buffer. Separate scoring uses the actual opening means and four
real loop reports. The first mean and first difference are
independent under the calibrated instrument.

The native calculation uses the original initialization, ring
gradient and spectral exponential. The independent calculation
uses a [separate initialization, gradient and exponential](../../unison_loom/reader.py).
Both have identical inputs. Two further controls use native
arithmetic and perturb only the first opening difference at
the later departure address, edge 964 between homes 0 and 3.
The shifts were $2.220446049250313\times10^{-16}$ and
$1.000088900582341\times10^{-12}$ in binary64. Both changed
the initial link calculation. The comparison holds all 749
actual gain vectors fixed. It makes no alternative settlement.

## 2a · Implementation differences

For predictions $p$ and $q$, use the length of their difference
divided by $\sqrt3$, the error of one projection onto a unit
vector. Compute this separately for each label and for the
concatenation of all labels so far. Each triple below gives the
first labels **above 0.1, 1 and 10** in that order. These are
descriptive crossings. The first threshold is the numerical
budget of the departure study.

| Comparison to native | Opening, single | Opening, prefix | Loop, single | Loop, prefix |
|---|---|---|---|---|
| Independent | 131, 143, 159 | 130, 140, 152 | 128, 138, 152 | 125, 135, 147 |
| One spacing | 143, 153, 169 | 139, 150, 161 | 138, 148, 161 | 134, 146, 157 |
| Small shift | 127, 136, 158 | 124, 133, 147 | 123, 130, 147 | 120, 130, 141 |

Through label 66 all six prefix gaps are below $10^{-6}$.
Through label 119 all six remain below 0.1. At label 561
alone the independent forecast differs from native by 20.56
on openings and 28.83 on loops. This precedes the departure.

## 2a · Which predictions fit the measured readings?

The [fixed comparison](PRECISION_PLAN.md#2a--actual-observations)
uses 15 windows, two instruments, four residual power tests
and six signed projections. It allows 1% total error over 300
tests on this retrospective study. The projection cutoff is
4.14941 detector standard errors. Under each tested conditional
mean, the Gaussian errors retain variance 3 after conditioning
on contrasts and steering errors. The projection onto a
forecast difference is more sensitive to that direction
than the sum of squared residuals across all directions.

* The native forecast passes all residual power and projection
  checks. The largest absolute projection is 2.335 rounded up.
* The three alternatives pass both checks through the window
  97–128. Each fails its projected comparison on **both**
  instruments in every window from 129–160 onward. In that
  first failing window even the one-spacing shift gives
  projections of 8.70 on openings and 19.22 on loops.
* Every alternative fails the power test from 161–192 onward.
  In 129–160 the small shift also fails on both instruments,
  and the independent implementation fails on loops. Some
  extreme tail probabilities round to zero in the archived
  calculation.

For labels 563–750, the measured window used after the
departure, each entry gives the joint gap followed by the
root mean squared gap per scalar in the same units.

| Comparison to native | Opening | Loop |
|---|---:|---:|
| Independent | 312.62 / 0.520 | 400.78 / 0.577 |
| One spacing | 303.80 / 0.506 | 400.41 / 0.576 |
| Small shift | 312.25 / 0.520 | 400.90 / 0.577 |

Summing over the six disjoint address groups of the
[departure results](beacon.json) reproduces the native and
independent powers and their squared gaps for this window.
The overlapping home group is excluded from that sum.

## 2b · Limits

A long prediction using exactly the generator's arithmetic
is sensitive to small numerical differences. The record
therefore leaves the late interpretation dependent on the
implementation. These comparisons do not determine an exact
arithmetic trajectory or prove chaos. The crossing labels
describe this one history, addresses, methods and platform.
No physical signal speed or change of clock follows. The
[local transfer comparison](TRANSFER.md) uses measured
quadratures directly and does not propagate an initial
numerical estimate through these labels.

## Replay

Use the pinned directory from the repository root. The
archived calculation ran on arm64 with Python 3.12.6, NumPy
2.3.5 and SciPy 1.18.1. Other arithmetic libraries can change
the late values.

~~~sh
python -m model.candidate_laws.unison_shuttle.beacon.precision ../runs/shuttle-L3-1020040
python -m pytest -q model/candidate_laws/unison_shuttle/beacon/test_precision.py
~~~
