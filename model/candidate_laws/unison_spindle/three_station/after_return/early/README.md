# Can a receiver work from one journal?

**One earlier choice can be recovered from later readings on
each of the four published Spindle L3 spheres.** Each receiver
can use the complete delivered set of reports. At the home
where the trip started, the local loop reports point the right
way in all four histories but fall below the planned threshold.
The same decoder fails on a much later choice in the public data.

[Early plan](PLAN.md) · [Eight complete settlements](manifest.json)
· [Score tables](scores.json) · [Late plan](../BLIND_PLAN.md)
· [Late scores](../blind.json) · [Replay](../REPLAY.md)

## 1 · A reversible choice

Use the [four original releases](../../../seal_survey/REPLAY.md).
Read each at home 0, home 1279 and the departing home below.
Each receiver verifies its own seal and the same active record.
At the chosen contact one neighbour is a single, the other
has a double or vacancy. One possible setting sends the
discrepancy across, the other leaves it at home. In either case
the other intervening contacts have single partners and leave
both loads where they are. The next meeting returns the mark
to its initial home. The [selector](start.py) takes the first
eligible label and lowest edge index. Repeating the search
with either choice gives the same selection.

For each start run the whole law twice, once with that opening
pair retained and once with its two errors exchanged. Give the
two runs independent new loop and close errors. Both reach the
original consent label and complete delivery. The only changes
of signed current are opposite units on the chosen edge on
writes 2 and 3. The observer can read the verified route from
the transactions. We hide those answers to test the field.

## 2a · Predict two alternatives before reading the meters

The [decoder](../blind.py) gets the layout, ballots, initial
loads, first opening differences and all other opening comparison
signs up to the forecast horizon. The sign at the chosen contact
is masked. The first contrasts set the initial link rotations.
The common electric contribution cancels from each later ordering.
For each of the two settings reconstruct the contacts in the
latest legal batches. Propagate the actual nonlinear link equation
to get the two conditional meter means. No hidden link, seed,
hand readout, later electric level, observed path, calibration
run or target meter enters these means.

Both alternatives are tested against independent full settlements.
The [early reader](score.py) predicts the first 48 writes only.
It never stops an experimental run there. This is a conditional
reconstruction of a settled history. Future settings relative to
the missing choice are known. Predicting unobserved future settings
in real time is a different task.

Write $p$ for the prediction given a hold, $n$ for the prediction
given a trip, and $y$ for the measured vector. Define

$$
 z=\frac{(p-n)\cdot[y-(p+n)/2]}{\sqrt3\,\|p-n\|}.
$$

Given the settings, the ideal independent Gaussian instrument
gives unit scatter and mean $\pm\|p-n\|/(2\sqrt3)$.
Require the correct sign, magnitude above five and an error
below five from the predicted mean. Also require the true
branch's residual power divided by three to have two-sided
chi-square tail above $10^{-6}$ with one degree per scalar.
These are model checks on reused data. A large score alone
does not select between all possible models.

### Published readings on labels 25–48

| History | Home and edge | Recorded | Home loops | All loops | All electric closes |
|---|---|---|---:|---:|---:|
| L3-1804 | 82, 390 | Trip | −4.76 | −27.36 | −16.96 |
| L3-2804 | 73, 244 | Hold | 4.18 | 20.68 | 10.67 |
| L3-3804 | 320, 6 | Hold | 4.02 | 24.05 | 15.44 |
| L3-41004 | 1193, 466 | Trip | −4.89 | −26.82 | −15.79 |

The home loop was the primary comparison. **Zero of four pass.**
Both full sets pass on all four public deliveries and on the
eight additional settlements. The full measurements include
the sender. For the panel at least ten corner steps away,
the published electric scores are −6.12, 1.32, 4.43 and
−4.47. Only the first resolves. The corresponding distant
loop scores are all inconclusive. The [tables](scores.json)
include 10–24, every residual and both settings. Across early
panels the largest absolute deviation from a predicted score
is 2.93. Rounding each first contrast one floating step away
from zero changes the scores by less than $10^{-8}$.

### The late precision failure

On L3-1804 hide edge 1722 at 199, with all other opening signs
through consent. Here positive means the long trip. Both
alternatives predict the same duration. The 494 loop scores
on 202–316 are 11.16 and −10.32 on the two fresh local runs.
The public long trip gives **−0.71**, with residual tail
$5.69\times10^{-14}$. Changing the local initial contrasts by
one floating step gives **1.62**, with tail $1.91\times10^{-11}$.
Both fail. The public and local long histories have the same
first contrasts and transaction records. Agreement there does
not make late analog forecasts portable. This is consistent
with [earlier replay differences](../../../seal_survey/REPLAY.md#how-far-does-a-fresh-execution-agree).
The [late paired detector](../README.md) uses fresh measured
differences and a separate measured calibration.

## 2b · What could a returning charge tell its sender?

A supplementary comparison subtracts the two fresh scores
in the order hold minus trip and divides by $\sqrt2$. The
model midpoint cancels. At the four sending homes the fresh
loop contrasts on labels 25–48 are 8.53, 3.52, 3.83 and 5.65.
The first and fourth challenge a [purely prompt reading](../README.md#2b--a-clock-test-of-purely-prompt-propagation)
under the stated assumptions. A home uses its own later writes,
with reference interval $\pi/(6\log3)$ in modular units.
No round-trip length or expansion rate follows from the number
of contacts. The delivered records give both the chronological
ordering and the evidence for an enduring response.
