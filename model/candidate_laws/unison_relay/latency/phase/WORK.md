# Can a local observer measure the work of a reroute?

**Home 3 can resolve a difference between its two exits on
repeated preparations.** In 64 new complete settlements it
measured a mean difference of 0.199 ± 0.036 on the midpoint
work convention. The prediction was 0.179. Each reading used
only home 3's own third record. There is still no measured
counterpart that gives up this amount.

[Plan](WORK_PLAN.md) · [Acquisition](exposures.py) ·
[Receipts](work_receipts.json) and [deliveries](work.npz) ·
[Reader](meter.py) · [All measurements](meter.json) ·
[Finite comparison](work.py) and [bounds](work.json) ·
[Lean implications](Cost.lean) · [Tests](test_work.py)

## 2a · A measurement without a twin

The original [phase experiment](README.md) changes which of
4 and 8 receives a double from 3. The preparation reaches the
same two candidate exits on the third write. Hold the first two
field updates fixed. In fresh repetitions on 202612337, keep
the initial phase zero and refresh the draws as in the plan.
All 64 reached the measurement. All ran through settlement
with opposite service replay and 20 agreeing receivers. They
give 747 active writes and 1,280 seals. Count $\pi/(6\ln3)$ per
active write at 3. The statistics pool independent continuations
of this one opening, including cases where the double stays.

On each of the two seams, let $m$ be the mean of the opening
offers and $r$ the electric close minus the recorded gain at 3.
Use $\delta$ for the value at 3–4 minus the value at 3–8. Home 3
is the lower endpoint on both. These readings compare the work
assigned to sending the unit to 8 instead of 4. They can be
taken with either observed destination. They cannot show a
particular transfer occurred. The comparison words do that.

| Reading | Formula | Predicted | Mean | Standard error | Mean ± 3 errors |
|---|---|---:|---:|---:|---:|
| Source applied first | $\delta m/6$ | 0.28900 | 0.36115 | 0.05103 | 0.208 to 0.514 |
| Kinetic change after the common force | $\delta r/6$ | 0.06895 | 0.03595 | 0.05103 | −0.117 to 0.189 |
| Midpoint work | $\delta(m+r)/12$ | 0.17898 | 0.19855 | 0.03608 | 0.090 to 0.307 |

All predictions pass the specified three-error comparison.
Two means resolve a positive difference. The kinetic comparison
still allows zero. The third reading averages the first two.
The two work conventions answer different questions and both
use the [registered action](../../../unison_loom/ACTION.md).
The experiment does not choose a unique physical energy.

The two Gaussian offer errors have equal variance 6. Their
average has variance 3 and is independent of their difference,
which controls the winner and turn. The closing error also has
variance 3. The gain subtraction removes the actual unit impulse.
The two resulting differences divided by 6 therefore each have
variance $1/6$ per continuation. A closing meter enters the
next appointments. Conditioning on later motion could bias this
sample. No later cut enters the test.

## 2b · Can the twenty local accounts add up?

This part is retrospective. Use the four [settled
histories](NEIGHBORS.md) with the phase at 2 zero or π, and
the offer at 9 unchanged or increased by one standard normal
unit. For a reading $F$, take the difference between phases at
each setting, then subtract the original difference from the
changed one. Call this the mixed difference.

Through close three the entire local record changes under
phase reversal only at **0, 3, 4, 7 and 8**. The offer affects
only **5, 9, 12, 14, 18 and 19**. These are unions over the
other setting. The [reader](work.py) compares all twenty
payloads directly including earlier imports, and checks the
commitments separately. The two sets are disjoint.

Consequently **every sum of separate functions of the twenty
local histories has zero mixed difference**. Each summand
sees at most one intervention. The functions may differ from
home to home and use the whole local past through close three.
The [finite implication](Cost.lean) also bounds the error of
any such sum by a quarter of the absolute mixed difference
from below on at least one history. On write four ten homes
have histories affected by both changes. The premise ends there.

| Phase contrast on the third write | Original | Changed | Mixed difference |
|---|---:|---:|---:|
| Field $K+V$ | 0.418530 | 0.399406 | −0.019124 |
| Staggered field $H_*$ | 0.211375 | 0.209504 | −0.001871 |
| Source applied first | 0.289002 | 0.289002 | 0 |
| Midpoint work | 0.178977 | 0.178977 | 0 |
| Integration remainder | 0.032398 | 0.030527 | −0.001871 |

A sum of local accounts would miss a field change by more
than 0.00478 on at least one history. With the staggered
expression the lower bound is 0.000467. The weaker offer
control has zero mixed difference on every row. Joint ring
terms, simultaneous comparisons of several homes, external work
and records arriving later are outside this exclusion.

### Why the field discrepancy cannot be charged to matter

The two exit impulses have equal squared norm. Both source
work prescriptions use only the exit levels and the same
common force on this prefix. Other gains cancel in each phase
contrast. In particular the [midpoint identity](Cost.lean)
gives the mean of the first and second predicted readings above.

For step $h=1/3$, gradient $B$ and momentum $E$, the
[finite step formula](../../../unison_loom/ACTION.md) gives

$$
H_* = K+V-\tfrac h2\langle E,B\rangle,\qquad
\Delta H_* = W_{\rm mid}+
\underbrace{\Delta V-\tfrac h2\langle E',B+B'\rangle}_{\text{integration remainder}} .
$$

The entire mixed difference of $H_*$ is in the remainder.
The reader evaluates all terms at 160 bits using the recorded
opening and actual gains. An independent matrix diagonalization
checks both work terms and $H_*$. An energy law for matter has
to account for an independently measured exchange. Interpreting
the finite integration error as a new particle or as gravity
would give a spurious source.

### What an experimental comparison must preserve

[Wu and colleagues](https://doi.org/10.1126/sciadv.aav4944)
compared two ways of measuring quantum work in an optical
experiment. The choice of measurement affected how much
coherence could be seen. The [work measurement theorem of
Perarnau-Llobet and colleagues](https://arxiv.org/abs/1606.08368)
concerns joint requirements on quantum work statistics.
Relay has yet to identify the corresponding energy measurement.
Here the observer reads existing offers and closes. A proposed
extra measurement on the moving hand must also predict how it
changes the sign at 4 and subsequent motion. Compare that
disturbance before interpreting a change in work.

## Reproduction

From the repository root read the saved records with

~~~sh
p=model.candidate_laws.unison_relay.latency.phase
python -m "$p.work"
python -m "$p.meter"
~~~

For new exposures run **exposures** under the same prefix
with the local Collider checkout path as its argument.
The acquisition verifies the saved observations on a repeat.
