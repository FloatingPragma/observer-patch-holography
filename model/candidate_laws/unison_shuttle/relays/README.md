# Can an observer see a choice travel?

On five settled Shuttle spheres, receiver 0 can follow the sign of
an early fair contact to other homes. **A later transfer, an electric
reading and a loop reading all carry information about that choice.**
The electric response becomes unresolved after accounting for
the intervening current. Allowing the current to change matters
when inferring a [speed limit](CLOCKS.md).

There is also a return influence. At home 752 on start 1130007
a double has two outlets tied on both immediate and accumulated
transfer. The charge gradient favours 728. Two separate readings
favour 708, and that is where the double moves at its first
contact. [What predicts that move?](STEERING.md) gives all eight
cases where the two meters resolve a reversal, the failed
comparisons and [one fresh test](HELD.md).

## 1 · Which records count?

[Shuttle](../law.py) orders contacts by the previous closing
measurement. The split at a contact uses fresh offers.
Each of the [five original L3 settlements](../journeys/README.md)
starts from an ordinary random neutral preparation with 1,280
homes, 1,920 edges and a quiet opening. This analysis reuses
their deliveries. The [sixth settlement](HELD.md) tests steering
separately. There is no changed repair, imposed field or alternate
trajectory among the measured outcomes.

The records at **0** include the reports shared by every origin
at seal. **1279** receives the same active reports. Each origin
counts $\pi/(6\log 3)$ per active write on the stated hand
calibration. A label such as 3605 identifies an origin record.
It gives neither a universal time nor the date 0 first knew
a remote reading. The earlier inputs in the tests refer to
the order of production of those reports. The forecasts can
be checked retrospectively by 0.

[Replay](REPLAY.md) checks full Collider execution with a
second legal service order, commitments and both deliveries.
The tables retain the actual reported comparisons used here.
The two copies check agreement on these events and the
local orders. They count as one experiment.

## 2a · From a fair choice to a measured response

At each write from the second onward, select the first contact
at both of its homes when the arriving total is odd. Write
$s=+1$ if the lower address wins and $-1$ otherwise. These
choices are fair under the independent opening errors. The
first write also initializes transport and is excluded.

1. Read the posted order at each home. At each contact take
   the union of possible selected ancestors from both homes,
   regardless of which transfer actually happened. Discard
   every target reached by more than one source.
2. With a unique ancestor, evaluate the two integer split
   columns at that contact with every other offer order held
   fixed. Their lower-home gain difference is $\delta$. Keep
   nonzero differences. The preselection never reads the
   selected signs. [Influence.lean](Influence.lean) proves the
   unit initial difference, contraction under each common
   split and the bound $|\delta|\le1$ by conservation of
   positive and negative parts. The [reader](read.py) requires
   the actual column to match the delivered transaction.
   The unused column describes sensitivity only.
3. Measure the signed gain $f$, current opening mean $Y_t$,
   closing reading $C_t$ and next opening mean $Y_{t+1}$
   where available. The last two measure the same updated
   electric signal under the [balance](../../unison_loom/BALANCE.md).
   Test their changes from $Y_t$, separately and averaged.
   Repeat after subtracting $f$. Use $Y_t$ alone as a control.

The [edge tables](receipts.json) give 124,272 selected signs
and 381,086 affected comparisons including the sources. For
a target let $d$ be its minimum corner distance in hops from
**any** selected source corner on the same write. Thus at
$d\ge1$ it shares no corner with any source. The distance
groups overlap. Counts below include terminal starts. Scores
are natural logarithms of e-values. A larger positive score
is stronger evidence against the specified invariance.

| Start | Edges at $d\ge1$ | Next opening | Close | Average | Average at $d\ge2$ | Loops at $d\ge1$ | Absent turn | Reversed turn |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 12,567 | 187.74 | 226.32 | 268.40 | 20.88 | 52,312 | 29.88 | 125.96 |
| 818010 | 2,584 | 37.74 | 50.16 | 58.63 | 2.02 | 10,483 | 25.90 | 106.93 |
| 919006 | 5,929 | 71.57 | 82.34 | 90.86 | 1.93 | 24,903 | 38.68 | 160.35 |
| 1020040 | 10,113 | 196.05 | 229.12 | 298.26 | 20.08 | 42,362 | 23.03 | 117.10 |
| 1130007 | 21,975 | 350.08 | 379.83 | 478.81 | 10.60 | 89,798 | 17.94 | 68.55 |

At a shared threshold of $\log(280/0.01)=10.24$, all five
surveys resolve the gains at $d\ge2$. Three resolve the
averaged electric response there. No test resolves a response
at $d\ge3$. The largest log score among the opening controls
and the changes after subtracting the gain is 3.54 or less.
The [complete electrical scores](results.json) include the
source itself and all other retained edges.

### A separate loop reading

For each corner require a unique source across **every**
incident edge. Give the oriented sum of gains the name $G$
and the oriented sum of their differences the name $\gamma$.
Keep $\gamma\ne0$. Then $H=G-\gamma s/2$ is independent of
that source sign conditional on the other inputs. There are
[408,822 corner comparisons](loops.json). Test the next
complex meter pair after removing the turn

$$
Z_{t+1}\exp[-i(1/9,-1/6)(H+a\gamma s/2)].
$$

Set $a=0,1,-1$ for an absent, specified or reversed response.
Use the current pair unchanged as a control. The two scores
use $0.4\Im Z_3-0.6\Im Z_2$ directly and after multiplication
by the conjugate of a [prior reference](../transit/PHASE.md).
The independent isotropic Gaussian detector errors have the
same distribution after rotation. This argument averages over
the new detector errors. It requires no knowledge of their
realizations. Neither the specified turn nor the control
fails. Absence and reversal fail on all five surveys at
$d\ge1$. At $d\ge2$ the [loop tests](turn.json) leave both
alternatives open.

## 2b · Uncertainty and causal scope

The [opening](PLAN.md), [closing](CLOSE_PLAN.md) and
[loop](RING_PLAN.md) comparisons are retrospective. Under
joint invariance of the tested response to the selected
signs, sum the weighted responses per source first. For
each source use $X$ equal to this sum with weight $\delta$
or $\gamma$. Given these invariant sums the signs remain
independent fair choices. The product of
$\exp(\lambda sX)/\cosh(\lambda X)$ has conditional mean
one. The opening family uses the conservative denominator
$\exp(\lambda^2 X^2/2)$. The two laws of error required here
are fair opening choices and, for the rotated traces, isotropic
noise.

For tests needing the next write reserve 1/16 of each
nonempty write's factor and multiply its variable part by
15/16. Keep only the reserve if consent ends the record.
Under invariance among continuing choices, assigning the
common response also to stopped choices would only raise
the mean. Empty groups pay one. A later opening mean is
independent of its own winner sign. Its loop report is
formed from the incoming transport. A closing reading can
select the next order, so no later outcome enters selection
for its own test. Multiply through consent, then average
over the fixed rates and, for loops, scores and horizons.
This gives nonnegative tests with mean at most one under
their respective nulls. The shared threshold uses a union
bound over the 280 specified comparisons. It gives no
protection against other retrospective choices.

The sign tests establish a group response. An individual
edge dependence follows separately from the split calculation
and the common-input balance. These results allow transfer
relays through the surface. They do not identify a unique
three-dimensional distance, a universal propagation speed,
a stable particle species or a gravitational response.
