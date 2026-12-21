# Two clocks identify the same neighbour from ticks and waits alone

Observers 2 and 5 can each infer the same binary label left at 1 after
cancellation. They need only their own sequence of ready and wait
answers. The chance of a tick **one question** after a tick tends to
the same value in both classes. **Two questions** after, the rates
differ. Repetition identifies the class in the long-record limit.
The opening polarization changes the odds of the class. A single
run cannot in general reveal which polarization was prepared.

[Calculation](late_pair.py) · [Probabilities](late_pair.json) ·
[Clock limit](TWO_CLOCKS.md) · [Early phase response](OUTSIDE_TICK.md).

## 2a · A blinded clock test

Use the [two-listener opening](TWO_CLOCKS.md). Observer 0 has
a vacancy and $e_4$ or $e_3$, observer 1 a double, and observers
2 and 5 ground hands. The other hands, including 1's, are $e_4$.
Every other load is single, prices start at 3 and every edge starts
blank. Do nothing further. Each witness starts at its own opening.
No launch trigger, success condition, address, price or other
observer's answer enters the following test.

At each ready mark, score the bit one question later and the bit
two questions later. A ready answer is 1, a wait 0. For example,
ready, wait, ready gives $(0,1)$ for that first mark. Overlapping
windows count. The predictions are identical at 2 and 5.

| Class at 1 | Next ready | Second ready | Probability under $e_4$ | Probability under $e_3$ |
|---|---:|---:|---:|---:|
| T | .8620991396 | .8620793014 | .03349365 | .46650635 |
| D | .8620991396 | .8620781360 | .96650635 | .53349365 |

Call the class T if the long-run second rate exceeds the midpoint
.86207871868 and D otherwise. Both listeners will eventually give
the same answer almost surely. The distinction is small. This
statement gives no practical record length. A [second instrument](#2b--a-finite-comparison)
uses shared answers for a finite bound.

Across openings, $e_4$ minus $e_3$ gives zero contrast in the limiting
first rate and **$-5.04634\times10^{-7}$** in the second. A change
of mixture weights explains the entire effect. The late comparison
uses all histories. The [early score](TWO_CLOCKS.md) asks a different
question, so their opposite signs alone establish no oscillation.

## 1 · Why a binary memory suffices

Before 0–1 cancels, the two prices remain at the floor and contacts
between unequal loads with a single are blocked. Every filter acts
as a scalar on each of these upper inputs. Cancellation has the same
positive probability on every still-pending proposal. The two strict
detectors therefore give the [same table](TWO_CLOCKS.md#1--the-early-difference-survives-every-intervening-history-in-the-bound)
even if the release is late. After cancellation all loads remain
single and there are two spare halves. The unit seam is stable.

All future answers have exactly the same joint probabilities if we
sample one fixed label per hand from its triplet (T) and doublet (D)
weights at release and use the corresponding block throughout.
[Block conservation](LISTENERS.md) makes products of all later
effects insensitive to the off-diagonal blocks. A sharp answer 4
at 1 gives D. Answers 0 and 3 each give a half chance of D.
This is a representation of the record probabilities. It does
not supply a simultaneously measured extra label. At 1 the change
of D probability is $\sqrt3/4$. Both other neighbours of either
witness are always D. The witnesses themselves are always T.

### Where the first question finds each neighbour

Use the [ready-mark limit](TWO_CLOCKS.md#1--where-a-late-ready-mark-puts-the-listener)
within a fixed pattern of labels. The finite random prefix before
release cannot affect this limit. Conditional on any fixed such
prefix, the remaining ready count tends to infinity. All scores are
bounded by one, so one can average over the prefixes.

Put $\beta=1/16$, $r=e^{-\beta/2}$ and $a_n=e^{-\beta(3+n/2)}$.
At a late ready mark of witness $j$, the 210 placements of the two
spare halves have weights proportional to $a_n$, where $n$ counts
halves at $j$. The witness has uniform triplet weight. Every other
home has normalized weight $B=e^{-\beta G}$ restricted to its
label, where $G$ is the hand score operator.

This weight also applies just before the next question. At fixed $n$
the other placements are uniform. Offers missing $j$ preserve that
conditional weight **in the sum**. Ready filters take $B$ to a scalar
identity within each block. Quiet turns preserve it. Every payment
missing $j$ has a reverse also missing $j$ with the same product of
scalar factors. The chance that a proposal touches $j$ is constant.
One need not assume stationarity under a particular directed payment.

### What one intervening question changes

Let $m$ count halves at a particular neighbour. Put $g=a_n$,
$u=e^\beta g$, $v=(g^2+2u^2)/3$. The neighbour's ready probabilities
in its stationary weights are

$$
 b_T(m)=\frac{3a_m}{1+2e^{-\beta}},\qquad
 b_D(m)=a_m e^{\beta\gamma},\qquad \gamma=(3+\sqrt5)/2 .
$$

The baseline ready probability at $j$ is $(g+2u)/3$. Summed ready
and wait branches alone preserve that mean. The unnormalized ready
part is $\operatorname{diag}(g,u,u)/3$. A joint ready load applies
a turn with ground leakage $\tau$. In the next ready effect this
subtracts $\tau(u-g)^2/3$ times the neighbour's readiness $b$.
For a payment, the ready part contributes $v$ before the price
change. Sending multiplies this by $1/r$, receiving by $r$.
An intervening stable face only filters. Thus one neighbour
contributes the following correction to the second answer

$$
\frac{b}{82.5}
\left[-13\tau (u-g)^2/3
+v\big(1_{n>0}(1/r-1)+1_{m>0}(r-1)\big)\right].
$$

Sum over the three neighbours and take the weighted placement
mean. The multiplicities for $(n,m)=(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)$
are $171,18,18,1,1,1$. The [instrument check](late_pair.py)
compares the expression separately for each of 36 price, port
and label cases against the ordered pair operators including waits.

The reserve part has a definite sign. Pair a send with its reverse.
The weight $a_n v b$ increases by $r^{-2}$ at the new placement.
The net multiplier is $(1/r-1)+r^{-2}(r-1)=-(1/r-1)^2$.
Both corrections grow in magnitude when T is replaced by D.
At 2 and 5 the load term accounts for $-4.66145\times10^{-7}$
of the launch contrast and payments for $-3.84891\times10^{-8}$.

### A control at a different port

Use the [phase openings](OUTSIDE_TICK.md) separately, including
the ground listener in each. The probability of D at 6 changes
from .0040938994 to .0280600037 in the order $+i,-i$. No other
neighbour of these listeners changes label distribution.

| Listener | Limiting second contrast, $+i$ minus $-i$ | Part from a load |
|---|---:|---:|
| 15 | $+2.79301\times10^{-8}$ | $+2.57999\times10^{-8}$ |
| 16 | $+2.13027\times10^{-9}$ | 0 |
| 5 or 13 | 0 | 0 |

The axial port of 16 gives $\tau=0$. The non-neighbours have exactly
zero contrast for this late statistic. Their early payment histories
can still differ.

## 2b · Why the two records agree

At fixed labels, the finite channel between ready marks has a unique
stationary weight and no further eigenvalue on the unit circle, by
the [two-branch argument](TWO_CLOCKS.md#why-the-limit-is-unique-in-the-pattern).
Consequently the error in a bounded future mean after $k$ marks
is bounded uniformly over starting weights by $C\rho^k$ for some
$\rho<1$. A polynomial factor from a smaller eigenvalue can be
absorbed by increasing $\rho$ slightly.

Both scored bits are known by the second following mark. For two
windows $k>2$ marks apart, condition on the history through the end
of the first two marks. The same bound with exponent $k-2$ applies
to the later conditional mean, giving summable covariances. The
variance of the average over $N$ windows is therefore $O(1/N)$.
Chebyshev's inequality along square values of $N$ gives summable
error probabilities, and bounded scores fill the gaps between
squares. This proves almost sure convergence within each pattern.
The finite prefix before cancellation changes neither average.
Intersect the two probability-one conclusions, then average over
the common pattern. Independence of the two clocks is unnecessary.

## 2b · A finite comparison

Now give each witness two more readings on its own shared questions
with 1. It can see 1's incoming price $Q$ and 1's ready or wait
answer $y$. Start at the cancellation as ordered at 1. Keep the
first 1,024 such questions per witness, including faces and all
misses. The last question may occur at different ready counts for
the two witnesses. Neither sees the strict detector tags or uses
the other's decision. Some of the shared questions can coincide.

Under D the probability of ready is $d=\exp[(\gamma-Q)/16]$.
Under T the chance is at most $t=\exp[(1-Q)/16]$ for any prior
history. Add $\log(d/t)$ for ready and $\log((1-d)/(1-t))$ for wait.
Choose D for a positive sum $S$ and T otherwise.

Under T the conditional mean of the exponential of half the next
increment is at most
$A(Q)=\sqrt{td}+\sqrt{(1-t)(1-d)}$ because it increases with the
true ready probability. Under D the conditional mean with the sign
reversed equals $A(Q)$. At each shared event the incoming price
is fixed before the answers. The addresses are chosen independently
of those answers. Thus iterating conditional expectations and applying
Markov's inequality gives

$$
 P(\text{wrong class at one witness})\le
 \max_{Q\in\{3,3.5,4\}} A(Q)^{1024}<.00009235.
$$

Each deadline is reached almost surely. A union bound gives
**less than .000185 probability of disagreement** over a fresh
opening, with no independence assumption between the witnesses.
The class is the common variable in the joint record law. The
observable predictions include both agreement and a change in the
frequency of D decisions. For **each** observer that frequency rises
by at least $\sqrt3/4-2(.00009235)>.4328$ from $e_3$ to $e_4$.
Always answering T would give perfect agreement and zero rise.

### Direct readings

[Replay](shared_class.py) · [Counts by price, decisions and seeds](shared_class.json).
Three unconditioned openings use the original proposal generator
and comparison instrument until both listeners have their records.
The clock column gives each listener's own ready count from opening.
The scores use only the two shared readings above. The table also
shows the hidden phase tag for the audit.

| Opening | Tag at 1 | Clock 2, 5 | $S$ at 2 | $S$ at 5 | Decisions |
|---|---:|---:|---:|---:|---|
| $e_4$, seed 202622051 | 3 | 1876, 1824 | −141.44 | −115.98 | T, T |
| $e_3$, seed 202622052 | 0 | 1882, 1835 | −134.51 | −131.23 | T, T |
| $e_3$, seed 202622053 | 0 | 1784, 1786 | −149.95 | −144.35 | T, T |
| Conditional control on the first opening | 4 | 1876, 1815 | +51.66 | +57.39 | D, D |

All three original decisions at each witness were T. For a separate
control replay the first seed through the
strict repair. Retain the setting, both work answers, tag at 0 and
the subsequent random stream. Condition just the last sharp answer
at 1 on 4 instead of 3, a positive branch of that same instrument.
Both witnesses switch. This control is conditional and shares a
prefix with the first run. Neither the three trials nor the control
estimates the small error probability. That bound comes from the
one-step readiness limits. There was no sampling test of the far
smaller difference in the tick-only statistic.

## What this answers for OW-08 and OW-29

Duet predicts an enduring record shared by two observers after a
pair disappears. The agreement can be explained by one locally
retained class repeatedly affecting future admissions. It survives
hiding the payments, and its effect depends on the comparison port.
There is no identified propagation of that class to another home.
The receipts alone give no two- or three-photon channel. Recovering
a transverse field still requires the [paired evolution and clock
calibration](TWO_CLOCKS.md#2b--scope-for-ow-08-and-ow-29).

A discriminating measurement would retain the same local class
weights and price histories while changing the phase. After the
last cancellation a change confined to T–D coherence gives exactly
the same later answers by block conservation. Detecting that phase
requires an earlier interaction with a surviving probe.

From the repository root reproduce the sums and all four histories
with

~~~sh
python -B -m model.candidate_laws.duet.openwave.late_pair
python -B -m model.candidate_laws.duet.openwave.shared_class
~~~
