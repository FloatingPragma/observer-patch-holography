# Locating a cancellation by the first receipts of work

**Any three members of face 7 can locate a hidden cancellation
among twenty possible source edges.** They use the times of
their first half-unit receipts over repeated openings. The two
other members can test the resulting prediction independently of
the location fit. One comparison uses only the first 1,024 face
questions, including waits and misses.

[Calculation](first_light.py) · [Intervals and predictions](first_light.json)
· [Duet](../SPEC.md) · [Earlier late-payment test](OUTGOING.md).
Run `python -B -m model.candidate_laws.duet.openwave.first_light`
from the repository root. These are bounds on probabilities and
means from the law, with direct checks of individual histories.
There is no sampled localization rate.

## 2a · What the five listeners do

On the twenty-home sphere use the usual offer lottery. Prepare a
vacancy and a double at the ends of any one edge disjoint from
face 7. Every other load is single. Prepare all prices 3, blank
edges and the upper ray $e_4$ everywhere. Keep the edge secret,
repeat the preparation independently and allow either orientation
of the signs. No steering or selection follows the opening.

Each listener on face 7 counts **every question on that face**
from the start of its own list. It reports the number $N$ before
its first incoming half-unit of reserve. No source answer, local
hand probability, intermediate contact or earlier payment to a
different home enters the detector. Use the recipient's own price
increase. Before its first receipt it cannot pay. Record both the
mean count in the unrestricted test and the mean of this score
in the finite test,

$$
 S=\begin{cases}
 (63/64)^N & \text{if a receipt precedes question 1,024},\\
 0 & \text{otherwise}.
 \end{cases}
$$

A receipt before the first face question scores one. A source
that has yet to fire by the deadline gives zero, like any other
miss. The discount is a choice of readout applied afterwards.
The listeners can count the same face records through their
different receipts. The comparison requires no reconstruction of
the instant of cancellation on those clocks.

## 2b · Recover the source and predict two more readings

Use the known contact graph to count the fewest *edge steps*
from each listener to each source endpoint. Sort these two
counts. The following closed intervals are rounded outwards.

| Steps to the two ends | Mean $N$ | Mean $S$ | Prompt preload $S$ | Independent walks $S$ |
|---|---:|---:|---:|---:|
| 1, 2 | 43.9225–46.2541 | .6342–.6456 | .6513–.6514 | .6571–.6572 |
| 2, 2 | 60.9799–62.7674 | .5197–.5273 | .5323–.5324 | .5419–.5420 |
| 2, 3 | 70.7643–72.5024 | .4618–.4687 | .4731–.4732 | .4839–.4840 |
| 3, 3 | 82.4878–83.8176 | .3952–.3999 | .4041–.4042 | .4160–.4161 |
| 3, 4 | 86.9820–88.2025 | .3718–.3759 | .3800–.3801 | .3922–.3923 |
| 4, 5 | 94.1628–95.0595 | .3357–.3385 | .3427–.3428 | .3551–.3552 |

The observers are 2, 3, 8, 9 and 18. First use only 2, 3 and 8.
For example, if the three bands in order are $(1,2),(2,2),(3,3)$,
the unique edge is **0–1**. Predict $(2,3)$ at 9 and $(3,4)$ at 18.
Thus the means at 3 and 9 differ by at least 7.9969 shared
questions even though each is two steps from its nearer end.
A delay model indexed only by that nearest step count fails.
Both held listeners can test their own predictions in the same
openings. Their outcomes may be correlated with the first three.

The [table](first_light.json) indexes bands from zero in the
order above. Exhausting all 20 edges and all subsets of this
face gives six distinct patterns for each singleton, 14 or 19
for two, and 20 for every triple. This minimal count of three is
specific to this face and band readout. Reversing the source
signs can never be distinguished by this test. The signed
edge reverses but the future prices and payment probabilities
have the same law.

**Finite error.** Assign each empirical mean to its nearest score
interval. Keep inconsistencies as failures. The score intervals
for cancellation alone have gaps exceeding .018. With 40,000
independent repetitions at one hidden edge, the chance that
any of the first three means misses its expectation by .009
or more is below .01. The bound is $6\exp(-2n\epsilon^2)$
by the bounded-sample Hoeffding inequality and a union bound.
It requires no independence across listeners in one opening.
It covers statistical error under the prepared law. Errors in
preparation or clock matching require separate calibration.

## 1 · What carries the signal?

[The adjacent pair](ENCOUNTER.md) can disappear only on its
mutual load comparison. The floor blocks every unequal exchange
with a single. A successful strict repair removes both deviations,
spending two units of load cost. One unit stays on the source
edge and each endpoint receives half a unit. Every face stays
stable after this, and all loads remain single. The only route to
a first price rise at any listener is a chain of reserve payments.
This identifies the common source of the work. It leaves the
identities of individual halves after they meet undetermined.

* **Separated pair at equal cost.** At 0 and 5, for example,
  the same two deviations are separated and all other initial
  records are as above. The same floor constraint now blocks
  every departure forever. There are no first receipts.
* **Prompt preload.** Give singles at both endpoints a half each
  at opening and use singles elsewhere, all hands $e_4$ and
  blank edges. This supplies the same spendable work but one
  less unit of total cost. It skips the launch delay and keeps
  all hands upper. It gives a higher mean score at every
  separation.
* **Independent walks.** Keep the strict launch hazard, then
  let each half walk with its isolated directed rate in an
  upper background. This alternative allows twice as many
  departures from a doubly occupied home and makes no rate
  correction on entering an occupied home. It too gives an
  earlier response than Duet on this score.

The table even distinguishes these alternatives with the edge
unknown. Including the prompt preload gives 40 possible combinations
with interval gaps above .004. Including both controls gives 60
with gaps above .0028. The same error argument suffices at 810,000
and 1,700,000 repetitions respectively. A delayed release that
reproduces the same waiting law, hand preparations and payments
could still give exactly the same observations.

## Bounding the first-receipt times

Use rates in units of $1/600$ per proposal to **sum over**
unobserved questions. A face-7 marker has rate $b=12.5$.
The pending cancellation has constant success rate
$u=13\exp[-(6-2\gamma)/16]$, with $\gamma=(3+\sqrt5)/2$.
Both signs keep their upper rays up to phases until that event,
as the rejected exchanges apply no turn. The two strict work
filters are scalar on these inputs. The phase-4 analyser reads
$e_4$. On the upper block a turn has two eigenphases separated
by $\pi/6$. Its survival probability on any ray is at least
$\cos^2(\pi/12)$. The joint strict sign here is global, the
initial edge blank and the outputs factor. Thus the chance of
two phase-4 answers is at least $\cos^4(\pi/12)>.87$ on either
setting, for every source, even after a long wait. The calculator
checks that bound directly for both orientations and both settings
on all thirty edges.

After this cancellation, write $x$ for the unordered locations
of the two halves. Before a first arrival at $h$ there are 190
possibilities. A successful payment from occupied $i$ to adjacent
$j$ changes $x$ to $y$. Its rate with upper hands at both ends is

$$
 a_{ij}=\exp[-(Q_i+Q_j-2\gamma)/16],\qquad Q_i=3+n_i/2,
$$

where $n_i$ counts halves at $i$. This applies throughout the
two-phase-4 branch. On every other branch only the original
source homes can leave the upper block. For a lower rate bound
replace the contribution $\gamma$ of each of those homes by zero.
These bounds apply conditional on **every past history**. They
allow changes of the hands and their correlations with placement.

Let $V$ bound the expected sum of $1,z,z^2,\dots$ over all
face markers before first receipt, starting from the given
placement. Set $V=0$ on arrival. For an upper bound check

$$
 b-b(1-z)V(x)+\sum_{x\to y}a_{ij}[V(y)-V(x)]\le0.
$$

Use the upper rate for positive differences and the lower rate
for negative ones. Reverse the inequality and the choices for a
lower bound. The first two terms are the immediate marker reward
and discount on its continuation. Every other proposal either
moves one half or leaves the placement unchanged. In particular
a face marker cannot also deliver the half.

The program uses a sparse solve only to propose these bounds.
It rounds each potential onto an integer grid and checks every
inequality by integer arithmetic. Rates have outward enclosures
from rational bounds on $\sqrt5$ and adjacent alternating Taylor
sums of the exponential. Sum the drift inequalities up to arrival
or a finite cutoff. The remainder vanishes with the cutoff since
from any placement a bounded sequence of payments to $h$ has
uniform positive probability. This also gives a finite mean.
Adjacency-preserving permutations map all 540 source-edge and
non-endpoint listener combinations to the six representatives.
Only the reduced payment bounds need this symmetry. The upper
phase probability was bounded separately at every actual port.

Combine the upper-hand and unrestricted intervals for the
initial placement with weights .87 and .13. This is conservative
because the first interval is contained in the second. Before
the cancellation the corresponding bounds are

$$
 \frac{b+u V(x_{\rm launch})}{u+b(1-z)}.
$$

For $z=1$ this gives the mean count. For $z=63/64$, subtract
$1-z$ times this expression from one to obtain the bounds on
the mean of $z^N$, reversing endpoints. Subtract at most $z^{1024}$
from the lower bound for the deadline. The native checks replay
one positive route to each listener after a waiting face question
for both a strict and a prompt launch. The intervals require no
such routes to be selected.

## Scope for OW-08 and OW-29

This is an arrival-time comparison from a single cancellation
with an accounted work budget. A scalar payment mechanism explains
the direction and timing differences. The step counts are
contact separations. Calibrated lengths, elapsed time in seconds,
transverse polarization and an interpretation of the outgoing
signal as radiation remain open. In particular the [field
implication](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and [scaled Ampère update](../../../../Lean/Screen/ScaledMaxwellStability.lean#L271)
would require measured fields and a calibrated common step.
A [separate comparison](PLATEAU_WAVE.md) tests those hypotheses on
signed edge readings. The charged species and the two- and
three-photon channels also remain open.
