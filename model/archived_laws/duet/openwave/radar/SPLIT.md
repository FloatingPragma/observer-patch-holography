# Can the returning hand carry two different conserved charges?

**Observer 1 can distinguish two visit orders on repeated trials.**
After four round trips, reversing their order changes the probability
of phase answer 4 by .50826. A fixed charge that distinguished the
two upper levels and survived each return on this hand alone would
predict zero difference. All four trips refund their full cost.

[Calculation](split.py) · [Turn calibration](../frames/AXES.md) ·
[Duet](../../SPEC.md) · [Common link phase](../CENTRAL.md)

## 2a · A comparison with every outcome retained

On L0 put a double at 0 and a vacancy at 2. In a second experiment
reverse the signs. Use singles elsewhere, reserve 3.5 at every home,
blank seams and the upper ray $e_4$ throughout. A letter $j$ means
move the tested sign from 0 to $j$ and back. Use the setting that
moves the sign on each leg. Compare 6611 with 1166. Then move the
opposite sign from 2 to 1. Cancel on 0–1 with setting 0. At 1
score phase 4 against every other answer.

Supply the addresses and settings. Repeat each offer until both
participants answer ready. Retain each wait, work answer and phase
tag. A ready answer gives one tick on its own home clock, including
when the partner waits. Home 0 records the order of departures and
returns. Its final contact with 1 identifies the detector event.
The local tick counts can differ across runs. The comparison uses
no conversion between them.

| Initial sign at 0 | 6611 | 1166 | First probability minus second |
| --- | ---: | ---: | ---: |
| Double | .776467 | .268206 | +.508260 |
| Vacancy | .408332 | .916593 | −.508260 |
| Either sign, with a hold before each leg of the trips | .933013 | .933013 | 0 |

The hold uses the other load setting at the same address. It adds
clock answers and cancels the next turn on the sign. The same paid
moves follow. Shortening the bare trips to 61 and 16 gives a
difference of +.169420 for the double and −.169420 for the vacancy.

These are calculated probabilities. For a resolution check, 256
independent trials per main setting would give simultaneous 99%
Hoeffding intervals on the four probabilities with half-width
$\sqrt{\log(800)/512}<.115$. Even twice the combined half-width
is smaller than .50826. No such sample is claimed.

## 1 · Why the sign reaches the detector

An ordinary departure costs one reserve unit and the return refunds
one. Each home pays half after exchanging carried reserves. The two
reserves go from 3.5 to 3 and back. The return edge is written, so
both the hold and the refund are affordable at 3. Each round trip
restores all loads, reserves and seam readings. The last move 2→1
costs one. Cancellation is funded at reserves 3.5 and 3. On every
attempt the joint approval probability is at least $\exp(-7/16)$
because scores are nonnegative and both reserves are at most 3.5
before that attempt. The waiting tail is bounded by a geometric tail.
Every list therefore finishes with probability one.

While the sign survives, a ready or wait answer acts by a scalar
on its upper hand. The link also acts by a scalar there. Each odd
operation factors into separate turns and, for a move, an exchange.
Only the displaced single undergoes a sharp measurement. Its ray
can change later waiting times. It cannot change the upper ray
following the sign. The other sign reaches 1 with an upper hand
regardless of that single's history. At cancellation the joint minus
acts on the whole upper product by one common sign.

The [replay](split.py) inserts each of the three retry masks before
each approval. At every ordinary step it checks the
[branch operators](../../quantum/instrument.py) on the full
five-dimensional input space of the other hand. Every branch maps
the sign into the predicted output ray, or leaves it in its input
ray on a retry. Zero branches have zero weight. At cancellation it
sums all 225 approved detector branches and compares the marginal
with the native comparator. The argument above covers arbitrarily
many retries.

## 2b · Predict the answer from four earlier tables

Use the [archived double calibration](../frames/survey.json) at 0.
The [frame reader](../frames/FREE.md) extracts the initial vector
$x$, the tag-4 contrast row $y$ and the three hold rotations $H_j$
from the baseline and one extra hold per neighbour. These are
coordinates for detector probabilities. The application assumes
the same port convention and analyser across the two openings.
The different reserve and approach of the opposite sign drop out
by the upper-hand argument.

Write $s=+1$ for a double and $-1$ for a vacancy. On the return leg
the endpoint and setting both reverse. Thus a letter has map
$R_j=H_j^{-2s}$. The final setting gives $H_1^{-1}$ on the tested
hand. The prediction for the word $j_1\ldots j_k$ is

$$
P_4=\frac{1+y H_1^{-1} R_{j_k}\cdots R_{j_1}x}{2}.
$$

With the extra hold each $R_j$ becomes the identity. The forecasts
agree with the replay within $10^{-11}$ on all twelve comparisons.
This tolerance checks arithmetic on supplied probability tables.

## 1 · A bound for every proposed axis

Suppose a fixed Hermitian charge on the upper two levels at 0 has
two different eigenvalues. Suppose each paid return conserves that
charge for every preparation. Both return unitaries must preserve
each one-dimensional eigenspace. They are diagonal in the same
basis and commute. This predicts identical answers in the two orders
for any common final detector with no separate order input. Choosing
a different basis at each home cannot change a closed return to 0.

One can also bound how much the proposed eigenstates mix. Use the
three neighbours 1, 4 and 6. The [measured axes](../frames/AXES.md)
$m_j$ have pairwise dot product $-c$, where $c=1/\sqrt5$.
The exact values follow from the [port rule](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
For a candidate Bloch direction $n$, the probability to flip between
its two labels after $k$ identical trips is

$$
\sin^2(k\pi/6)\,[1-(n\cdot m_j)^2].
$$

This follows by rotating $n$ through $k\pi/3$ about $m_j$ and
taking half of one minus its overlap with the initial direction.
Two of the three projections have the same weak sign. The smaller
absolute projection in that pair is at most
$\|m_i+m_j\|/2=\sqrt{(1-c)/2}$. A unit vector along their sum
attains this bound since the third absolute projection is
$2c/\sqrt{2-2c}$, which is larger. Thus for **every** proposed split
some neighbour gives a flip probability at least $(1+c)/8=.180902$
in one trip and $(1+c)/2=.723607$ in three. These are sharp bounds
for a hypothetical split measurement. The actual tag test above
requires no choice of that measurement.

## Scope

The [transported work sign](../STRICT.md) persists on every trip.
An internal polarization with no charge split explains the order
effect. The [central response](../CURRENT.md) is scalar on this
doublet and is compatible with these results. The full
[whole-charge theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L724)
requires a physical electric direction and colour neutrality.
Neither follows from the transported work sign. A larger carrier,
compensating charge in a different system, or a detector using a
separate record of the path can evade this test. The upper
polarization becomes readable here at cancellation. The
[surviving sign](../CARRIED_CURRENT.md) alone has no such native
readout before then.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.split
~~~
