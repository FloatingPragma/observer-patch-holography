# Can the measured transfer histories occur under continuous draws?

**1 · 2a · 2b.** Yes, for each of these three finite pairs separately.
On L3-1663001 compare the [ordinary history](../clock_past/fresh/README.md)
with one [outbound setting](PLAN.md) or the [ordinary-launch reply](RETURN_PLAN.md).
Observers A (0) and B (1279) can compare the signed transfers after sealing.
Each pair of transfer tables through the indicated active writes occurs with
**strictly positive probability** under the ideal continuous law with
matched inputs and that one offer reversal.

| Paired setting | Through | First-pulse witness | Local orders preserved |
|---|---:|---|---|
| B 15, swap on write 16 | 37 | [Commuting angles](b15_phases.json) | All |
| B 109, swap on write 110 | 131 | Identity | Every comparison involving a nonzero transfer |
| A reply on write 174 | 198 | 3 radians on seam 1882, identity elsewhere | Every comparison involving a nonzero transfer |

The witnesses establish existence. They were chosen after seeing the records.
They do not estimate the first pulse or a typical probability. Each pair
uses its own witness. Preserving the transfers can leave different
appointment sequences, hand readings, closing values and later histories.
The test makes no inference about the exact probability of a seed,
a complete continuous record or a joint three-setting experiment.

## Why an open set suffices

The initial loads and the ballot permutation are allowed discrete draws.
The first service follows that ballot. The [checker](feasible.py)
uses the observed offer winners, reversing just the selected bit in
the other arm. It checks the resulting integers on **every** seam.
Before each slot the stock is the opening load plus all preceding
signed transfers there. If the stocks are $a,b$ the new lower-home
stock is $\lfloor(a+b)/2\rfloor$ plus the winning bit when the sum is odd.
Both vacancies and doubles remain before each tested write.

In the relaxed test only relative orders between **two zero transfers**
may change. At every home each seam retains all its preceding nonzero
transfers. Its two input loads therefore stay the same. Induct over the
new priority order, using the fixed winners. The same transfers result,
so the next opening loads agree. This argument uses all three pairwise
comparisons at each home, including the first against the last. It
applies to the gain-driven field, independently of hand records.

Let $C,C'$ be the previous noiseless central readings in each arm,
$D=C'-C$, and $N=C+\eta$ the baseline closing including the shared
fresh error. In the other arm the closing is $N+D$. For a seam $e$ let
$d_e$ be the lower minus upper opening load in that arm.
[Thread priority](../../unison_shuttle/law.py) sorts in descending order of

$$
 s_e=d_e(N_e+D_e)-|d_e|/2
$$

using $D=0$ in the baseline. Two zero load differences give an exact
tie resolved by the ballot. Check that order directly. Every other
required comparison $j$ before $k$ gives the strict inequality

$$
 -d_jN_j+d_kN_k < (|d_k|-|d_j|)/2+d_j D_j-d_k D_k .
$$

The linear solver proposes a common $N$ for each write. Round it to
multiples of $2^{-32}$ and verify every inequality with integer arithmetic
on the left and 775-bit Arb enclosures on the right. All required strict
margins exceed $2^{-20}$ in priority units. [Identity](analytic.py)
or [commuting](commuting.py) recurrences evaluate the same field for the
specified first pulse and fixed gains. The angle file is read as binary64
numbers, used exactly. Later pulses affect hands. The field update uses
the initial links and subsequent signed gains.

The first pulse on each seam is the scaled offer difference. Its rotation
is periodic with period $2\pi$. Add or subtract whole periods to ensure
the measured strict winner even at an identity rotation. There are no
first-write reversals here. All later offer differences can independently
take their measured strict signs. For each write the required closing
error is $N-C$, shared across the arms. The common prefix permits the
same construction with $D=0$. By continuity of the finite field recurrence
and the strict margins, an open neighborhood preserves these conditions.
The ideal joint Gaussian draws have positive density there. After the
finite prefix [almost sure termination](../../unison_shuttle/README.md#settlement-agreement-and-scope)
applies to each arm.

## What the controls exclude

With identity rotations and all recorded orders the last feasible prefixes
are 18, 118 and 195 respectively. At the next write two rows have opposite
left sides and strictly negative summed right sides, approximately
$-0.12635$, $-0.18965$ and $-0.04107$. The [receipt](feasible.json)
records the rows. These contradictions concern that pulse and those
orders. A one-radian first pulse on seam 728 preserves all B 109 orders
through 127. The less restrictive transfer test suffices for the
[analytic nonzero check](nonzero.json) over all 1,920 seams in each pair.
It supplies positive mass for conditioning on each integer gain prefix.
No signal size or detector resolution follows from positive mass.

## Replay

The [compact packet](feasible.npz) holds ballots, baseline winner bits and
local appointment permutations relative to the baseline. The reader joins
these to the common [baseline](../clock_past/fresh/view/source.json),
[baseline gains](currents.npz), [outbound](view/hashes.json) and
[return](return_view/hashes.json) differences. From the repository root
with NumPy, SciPy and python-flint installed, run

```sh
python -m model.candidate_laws.unison_thread.signal_clock.feasible
python -m pytest -q model/candidate_laws/unison_thread/signal_clock/test_feasible.py
```

To reproduce the compact input from both authenticated deliveries of
each complete settlement, run

```sh
python -m model.candidate_laws.unison_thread.signal_clock.feasible \
  ../runs/thread-clock-past-166 ../runs/thread-signal-clock-167 \
  ../runs/thread-return-clock-167 /tmp/feasible.npz
```
