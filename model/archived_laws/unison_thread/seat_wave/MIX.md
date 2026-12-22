# Can one observer distinguish a joint field response?

**Yes on each of three new ordinary histories for the tested
alternatives.** The two sorts of moving discrepancy affect
loop readings together. The result survives combining the
separate predictions before applying the nonlinear loop
detector. The much smaller effect of linearizing only the
latest phase remains unresolved.

[Plan](MIX_PLAN.md) · [Complete receipts](mixture.json) ·
[Measured inputs and targets](measurements.npz) · [First reader](mix.py)
· [Results](mix.json) · [Composition control](combined.json)
· [Verification](test_mix.py) · [Replay](REPLAY.md)

## 1 · What moves and what is read?

Each run starts randomly. No imposed pulses or controlled
orders enter. Receiver 0 can verify the full active history
at seal, including the same orders and endpoint words
as receiver 319. At each origin an active write takes one
reference interval π/(6 log 3). We match corresponding
labels across reports after delivery. The controls use the
same clock and comparisons.

For each of the first 23 writes, a signed transfer follows
from the change of the lower address's load. Both endpoints
must agree. Separate moves of doubles past singles (D),
moves of vacancies past singles (V) and meetings of one
double with one vacancy (C). A move can occur partway through
a write. Each counts once. The comparison measures neither
identity through a later meeting nor persistence after it.

| L2 start | Writes to consent | D moves | V moves | C meetings | Loop readings withheld |
|---|---:|---:|---:|---:|---:|
| 1952001 | 1,289 | 477 | 447 | 39 | 14,904 |
| 1952002 | 133 | 583 | 365 | 40 | 14,904 |
| 1952003 | 186 | 334 | 426 | 43 | 14,904 |

## 2a · Which predictions use which observations?

The [existing decoder](../seat_stress/forecast.py) takes the
first offer differences, the supplied oriented ports and
the signed transfers through t. It starts with zero electric
reference and computes the calibrated kick and drift. Its
matrix variables are predictions derived from the recorded
inputs. No simulator link, noiseless loop, private hand or
seed is available to this reader. For label t+1 it predicts
both complex loop traces on all 162 rings. All four real
channels on 2 through 24 stay hidden. The [independent
implementation](test_mix.py) reads the higher endpoint and
checks the forecasts with later writes removed.

Write F for this prediction. Compare $F(C+D+V)$ with

$$
 F(C+D) + F(C+V) - F(C).
$$

The three terms on the right are control forecasts on the
same measurements. Only the original history ran as a repair
law. Meetings and the first offer differences are common inputs.

Allow a second control a different constant for each output
and any real combination of the twelve component predictions
on the right. This lets each observed channel borrow from
both blocks. The 13 columns are independent in each history.
Project each full prediction off the span of those columns.
A residual in the direction predicted by the joint evolution
would be hard to explain by any such fixed combination.

## 2b · What can the receivers distinguish?

For a fixed rival subtract its prediction from both the
observations and the joint prediction. Project the first
difference onto the unit direction of the second and divide
by √3. For the flexible comparison, project the observations
onto the normalized residual above and divide by √3. Conditional
on the inputs these are standard normal under the corresponding
null, because [loop errors do not enter the drive](WAVE.md).
A flexible comparison uses the full window of predictors at
seal. It has no access to the observed loop values when
selecting the test direction. Only the fixed forecasts are
made in prefix order.

| Start | Absolute fit, two-sided p | Add traces z | Flexible z | Linearize latest phase z |
|---|---:|---:|---:|---:|
| 1952001 | 0.214 | 52.88 | 38.05 | 1.92 |
| 1952002 | 0.950 | 52.73 | 38.00 | −1.12 |
| 1952003 | 0.996 | 53.81 | 38.91 | 2.01 |

The absolute check uses the sum of squared residuals divided
by 3 against 14,904 degrees of freedom. The first plan
allocates 0.01/12 to each test. All absolute checks survive.
In the last column use the exact preceding prediction and
replace only the most recent central turn by its tangent.
This tests the small effect [resolved with paired errors](IMPULSE.md).
All three scores fall below the planned one-sided cutoff.
Values of zero for tiny normal tails in the output files
denote numerical underflow.

### Could the detector create the nonadditivity?

This [follow-up](LINK_PLAN.md) keeps the same records and
applies the nonlinear detector after composition. For each
link let U, V and M be the predictions from C+D, C+V and
C respectively. Compare with a single evolution on C+D+V.
The two rival links $UM^\dagger V$ and $VM^\dagger U$ carry
the same gauge transformation at each endpoint. Both include
one copy of the common background. On the first kick all
three predictions agree within $1.5\times10^{-14}$ because
the measured gain enters as a commuting central turn.

On labels 3–24 the [reader](combine.py) applies the same
ordered loop product and detector to each link prediction.
For the final column also allow any common real interpolation
or extrapolation of their two output arrays. Remove the line
connecting them before scoring. Use 0.01/9 per test.

| Start | First order of composition z | Reverse order z | Any shared mixture z |
|---|---:|---:|---:|
| 1952001 | 57.15 | 56.70 | 53.85 |
| 1952002 | 51.79 | 53.02 | 49.61 |
| 1952003 | 53.12 | 54.87 | 51.37 |

Both simple composition laws fail. So does their common
mixture. The measurements can distinguish joint propagation
from these separate evolutions. They leave open other
descriptions, including nonlinear surface dynamics. A detector
of stable massive particles would also need to recover
propagation after release, rest and inertial response, and
a relation to independent ranges. Neither a particle spectrum
nor an extra dimension follows here.
