# Can two remote detectors spend the same release?

**Either detector can move. They cannot keep both moves paid at
the same time.** A second source admits the joint reading. Ordinary
transport of a finite budget accounts for the exclusion.

[Calculation](competing.py) · [Single receiver](THRESHOLD_PROBE.md)
· [Two separated half payments](../SPLIT_RELEASE.md)

## 2a · A common question for two detectors

On ordinary Duet L0 prepare opposite signs at 0 and 1. Put two
more signs of the **same** kind at 11 and 14. Use either orientation
of the source and either kind of probe. Start with all other loads
single, all prices at the floor, all edges blank and all hands $e_4$.
Release immediately into the free lottery.

Homes 11 and 14 both count every question on face 3, including
waits. On question 64 each reports whether its sign is away, as
shown by a single at its own home. The question itself cannot
change these loads. The homes can compare the very same event.
No selection on a departure, a funded offer or a clock origin
elsewhere is needed.

| Reading at that question | Probability bound |
|---|---:|
| 11 has spent a unit and has yet to recover it | above .001077 |
| 14 has spent a unit and has yet to recover it | above .001077 |
| Both | exactly zero |

These conservative lower bounds count only paths where the first
departure comes between questions 63 and 64. Independent responses
with the same marginals would have joint probability above
$1.16\times10^{-6}$. A common classical supply explains the observed
exclusion. This is a model prediction, with no measured photon count.

## 1 · Why the two expenditures cannot overlap

Only the source can move before cancellation. It leaves a static
edge and two spendable halves. While both probes are home, the two
halves have 210 possible placements. For each of the four sign
assignments, only six placements enable any departure. These are
the two ends of one of the three edges of either probe. Each costs
one unit. After any departure the reserves are at the floor, two
edges are written and no face can pay.

Even when a travelling sign reaches the common neighbour 10,
the two probes have the same sign and cannot cancel. Only the
probe's reversal can move a load. It refunds the entire unit,
restoring the two halves at those endpoints. This proves the claim
by induction through arbitrarily many movements.
The [finite check](competing.py) enumerates the 840 placements and
sign assignments, follows all 24 funded cases through reversal and
checks that each restores the original loads and edge cost.

The same restriction holds at every finite cut closed under earlier
questions of each participant. Disjoint questions commute on their
local registers. Move the cut to the front of a replay by exchanging
only disjoint events. It is then a legal prefix, to which the same
accounting applies. Two departures in separate journals cannot
overlap merely by choosing another alignment of those journals.

### A control which can spend twice

Keep the same two doubles at 11 and 14. Add a second opposite pair
at 8 and 18 to the pair at 0 and 1. All prices still start at 3.
One supported sequence has 63 stable questions on face 3, both
cancellations, then four payment paths

~~~text
0 → 6 → 16 → 11        1 → 0 → 6 → 15 → 10
8 → 17 → 12            18 → 13 → 14
~~~

Move 11→12 and 14→10. The [native witness](competing.py) gives
incoming loads $(2,1,2,1,1)$ on homes $(10,11,12,13,14)$ at the
64th question. Both observers record a single. This very rare
witness establishes positive support only. It tests the same
detectors with a different source preparation.

## 2b · Why each individual response has positive probability

Use the contribution in which both source outputs are in the
upper sector after averaging the hidden meter answers. Its weight
is $w=(1-(2-\sqrt 3)/8)^2$ by the [single-detector calculation](THRESHOLD_PROBE.md).
All other histories contribute nonnegative probabilities. Through
the first movement every approval in this component is scalar.

Use proposal weights in units of $1/1200$. Let $L$ be the directed
Laplacian of the [210 placements and initial row](threshold_probe.py)
with the cancellation and payment rates only. Let $h_A,h_B$ be
the columns of departure rates for 11 and 14. Each is nonzero on
three placements, with value $13\exp((2\gamma-7)/16)$. Set

$$
D=25I+L+\operatorname{diag}(h_A+h_B),\qquad
D v_1=h_A,\qquad D v_n=25v_{n-1}.
$$

Face 3 has weight 25 and leaves the placement unchanged. First-step
conditioning therefore makes the opening entry of $v_n$ the chance
that the **first** departure is from A and lies between questions
$n-1$ and $n$. The row sum of $D$ is at least 25 and off-diagonal
entries are nonpositive. Applying $D$ at a largest absolute component
bounds the inverse norm by $1/25$. The checker verifies every row's
residual below $10^{-12}$ with interval arithmetic at each of 64
steps. Errors accumulate by at most $64\times10^{-12}/25$.
The opening entry is .0017256815. A checked graph reflection
exchanges the two probes and the source endpoints, fixing the
unordered source. The second probe has the same bound.

After that departure, the probability per proposal of the refund
is at most $13p^2/1200$ where $p=\exp((\gamma-3)/16)$. This holds
for every displaced hand and subsequent record. The shared question
arrives before any refund with probability at least $25/(25+13p^2)$.
Multiplying by $w$ and the interval lower bound gives the table.
A stronger claim about radiation would require a separate
measurement of a freely propagating mode.

~~~sh
python -m model.candidate_laws.duet.openwave.radar.competing
~~~
