# Can late measurements distinguish two cancellation routes?

**Yes, conditional on the other recorded transfers.** On
L2-244191 a double and a vacancy disappear at label 27.
Homes 0 and 319 can use 5,909 later meter values outside
the source homes to favour the five-contact route by **5.97
detector errors**. Even allowing just one contact per write
for propagation, every home supporting those measurements has
time to receive all six release marks, then wait a whole write.

[Plan](PLAN.md) · [Reader](read.py) · [All windows](read.json)
· [Independent checks](test_late.py) · [Unrestricted comparison](../quiet/AMBIGUOUS.md)

## 1 · Which measurements count?

Reuse the twelve unmodified quiet L2 settlements. Among 161
cancellations on rings, 43 allow both arcs under the recorded
order and exterior currents. One has no later measurements.
For each of the other 42, use up to twenty subsequent active
labels. One reference modular interval $\pi/(6\log 3)$
corresponds to one active write of the named home.

Mark each home on the ring separately after its release write
$r$. In the slot calculation, both homes at a recorded contact
inherit the union of their marks. Use the actual local slot
order, including holds. In the version calculation each home
inherits only its own and its neighbours' marks from the
preceding write. Marks are a way of tracing possible paths
in the records. No extra message enters the simulation.

For a reading on label $t$ require every release mark by the
end of $t-2$ at **both** homes of an opening or **all** homes
around a loop. This leaves label $t-1$ for a full local wait.
The outside panels also exclude every meter touching any of
the release homes. The calculation uses no shortcut through
consent or final delivery.

## 2a · Reading the hidden route

Mask the internal gains on the release ring. The
[nonlinear reader](../relay/loops.py) starts from the first
opening contrasts. For each allowed arc it uses all other
observed gains up to the preceding write to predict the
selected opening averages and four loop channels. No scores
from earlier meters enter this comparison.

For measurements $y$ and predictions $a,b$, let
$g=\|a-b\|/\sqrt3$. The signed distance from the decision
boundary is $(\|y-b\|^2-\|y-a\|^2)/(6g)$. Its conditional
standard deviation is one. Its mean is $+g/2$ for route A
and $-g/2$ for route B under the declared Gaussian instrument. Opening averages are independent of
the differences used for turns and winners. The active closes
affect the order and are excluded from the scored meters.
Neither the opening average errors nor loop errors determine
the order, masks or later gains.

| Retained meters | Favour recorded route | At least five errors | Expected at least five |
|---|---:|---:|---:|
| Original, full windows | 42 | 39 | 39 |
| Slot order | 42 | 39 | 39 |
| One edge per write | 42 | 40 | 39 |
| Slot order, outside | 42 | 35 | 38 |
| One edge per write, outside | 42 | 34 | 37 |

Every history has at least one outside comparison above five
errors under each rule. In nine windows both routes permit
the actual crossing winners and the route taken is tied in
length or longer. All nine exceed five errors on both outside
panels. Some histories supply several overlapping windows.
The selections overlap too. No pooled significance is claimed.

**Example.** At corner 155 of L2-244191 the two routes
are 101 → 103 and 101 → 109 → 111 → 108 → 102 → 103.
The slot rule first admits outside meters at label 31. Those
13,531 scalar readings through 47 favour the longer route
by 6.12 errors (expected 5.97). The version rule first admits
outside meters at 34. The expected displacement on that
selection is 5.87 errors. The actual gains confirm the
longer route.

**Checks.** Moving each initial contrast one floating-point
spacing away from zero changes every score by less than
0.000002 errors and crosses no threshold. The smallest
correct-route two-sided residual tail is above 0.025.
Independent shortest paths and serial priority replay recover
the same masks. An independent field update using a Taylor
expansion and differences of residual squares reproduces
the scores within 0.000002 in this run. These checks leave
coarser physical precision open.

## 2b · What would make the separation timelike?

Suppose every [ordered exchange](../range/PLAN.md) used by
the test is causal in a Lorentzian reading, and the intervening
write at each supporting home follows a future timelike
trajectory of positive duration. Each release event can then
reach each supporting home causally before that timelike
interval. A causal path followed by a timelike interval gives
strict timelike separation. Neither these timing assumptions
nor a metric follow from the masks.

The comparison tells what can be distinguished on a sealed
history. Other records can themselves carry information about
the route. The alternative arc need not lead to the same
subsequent orders, motion or stop. The score excludes
the probability of those later trajectories and the prior odds
of the arcs. Later interaction, storage, or repeated
propagation could leave this information. Inferring a free
particle, a retarded field response or a three-dimensional
geometry would need additional measurements.

## Replay

The [manifest](../quiet/sample/manifest.json) has SHA-256
`29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b`.
Run from the repository root. The first command replaces
[read.json](read.json). Each `by_label` array starts at $r+1$.

~~~sh
python -m model.candidate_laws.unison_shuttle.late.read
python -m pytest -q -s model/candidate_laws/unison_shuttle/late
~~~
