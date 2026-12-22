# A phase at home 1 predicts later payments seen by 7 and 16

**After two circuits in the same direction, each listener sees two
payments on face 11. Retracing the first circuit gives neither.**
The total paid on all faces is 20 or zero respectively. The twenty
units were stored during travel. Cancellation itself refunds one
unit to the pair's reserves in both cases.

[Native calculation](outgoing.py) · [Phase readings and payment records](outgoing.json)
· [Duet L0](../../SPEC.md) is a candidate. The final law remains open.

## 2a · Withhold the bills

Start with blank seams and reserve labels 38 in halves. Home 0 has
a double ($t=1$) or vacancy ($t=-1$), home 1 its opposite and all
other homes singles. Use $e_4$ except for $(e_0+u e_3)/\sqrt2$
at 0, with $u=1,i,-1,-i$ on separate preparations.

Take two circuits of 0–4–7–16–6–0, each forward or backward.
Select the moving setting, both ready, work 3 and tag 4 at each new
single. Cancel at 0–1 with setting 0 and both ready. These are
specified histories through cancellation, with no intervening
question. The sign has ten moves and eleven ready replies on the
linked holder records. The final question is shared with 1.
Keep both final work answers and both phase tags. One specified
ordering through terminal readiness has probability between
$10^{-33}$ and $10^{-31}$ per opening. These are calculated
conditional probabilities. No sample is claimed.

Home 1 reads the travelling hand. Put $C_u=P(0)-P(3)$ for its
terminal phase labels. Form
$$
 Z=(C_1-C_{-1}-i(C_i-C_{-i}))/2 .
$$
Compute the reference $Z_0$ for the recorded turns and ready counts
with the travelling link phase omitted. Start with the $u=1$ hand.
Each ready tick applies the factors
$\exp[\beta(1/2-i)g]$ at scores $g=(0,1,1,\gamma,\gamma)$,
up to an irrelevant scalar. Apply the recorded port turn at angle
$-t\pi/6$ on each move. On cancellation apply the upper minus and
port 1 turn at $-\pi/6$. Normalize to $x$. With the work replies
summed, the odd-home detector gives
$Z_0=2\eta\overline{i x_0}x_3$, $\eta=(2+2\sqrt{22})/15$.
This reader needs no prices, seam readings or later face records.

The [independent calibration](../WORK_PHASE.md) gives
$\theta=5/18$. By the [travelling phase rule](MATCHED.md),
$Z/Z_0=\exp(i\theta I)$. The first pass uses blank edges, the five
second crossings each see magnitude one, and the last edge is blank.
Thus $|I|\le5$. Round $\arg(Z/Z_0)/\theta$ to the nearest integer.

| First, second circuit | Sign | $C_1$ | $C_i$ | $I$ | Predicted payment |
| --- | ---: | ---: | ---: | ---: | ---: |
| Forward, forward | + | −.091197 | .237345 | 5 | 20 |
| Forward, forward | − | −.010170 | −.147258 | −5 | 20 |
| Forward, backward | + | −.147552 | −.260788 | −5 | 0 |
| Forward, backward | − | −.002911 | .124108 | 5 | 0 |

The other four panels start backward and give the same indices
according to whether the second trip repeats the first. All 32
launches use the full terminal instrument. The smallest $|Z_0|$
exceeds .055. With the turns, filters and detector fixed, errors
up to .004 in each contrast and .005 radians in $\theta$ suffice
because
$$
 \arcsin(\sqrt2\,.004/.055)+5(.005)<(5/18-.005)/2 .
$$
The route also predicts which edges were crossed twice. The phase
checks this account independently of the bills. A phase change
without the calibrated reference would be ambiguous.

## 1 · Does the predicted work come out?

The ten odd moves add $10+2tI$ to the sum of squared seams by
the [crossing identity](../FIELD.md). The final strict exchange
removes two units of load energy, writes a unit seam at 0–1
and returns the remaining unit to the reserves. After that all
loads are single. Only face releases can change a seam.

For face vector $c$ and current seam readings $e$, a release
requires $|c^Te|\ge3$. It changes $e$ by
$-\operatorname{sign}(c^Te)c$ and pays the exact decrease
$2|c^Te|-5$ to one participant. The checker explores every
productive choice among twelve faces until none remains.
This ends since the squared sum is a decreasing nonnegative
integer. In the ordinary lottery each available release has
positive probability bounded below on the finite budget, so
the process reaches stability almost surely. Intervening reserve
payments and failed questions can change the waiting times.

Every stable endpoint retains exactly the signed unit on 0–1.
The total face payout is therefore $10+1+2tI-1$. Each double
winding admits 19 productive face sequences of lengths
2, 4, 6, 8, 10 or 12. Retracing admits only the empty sequence.
Each sequence was replayed through the native comparison with
a specified choice of recipients. The payment total is independent
of those choices.

## 2a · The listeners' clocks and receipts

Face 11 contains exactly 0, 4, 6, 7 and 16. Its two releases
after a double winding follow cancellation on 0's own list.
Every initially productive face includes 0. A newly productive
face shares an edge with a prior release, so its causal connection
also survives changes of order.

Sum the amounts a home sees paid on its incident faces, whoever
receives the money. After two forward circuits the possible sums
are 10 through 20 in steps of two at 7 and 12 through 20 at 16.
Two backward circuits interchange the ranges. Personal receipts
can be zero. Under the ordinary lottery the two releases of face 11
each choose a uniform payee conditional on their preceding history
and approval. Thus each listener has probability $1-(4/5)^2=9/25$
of receiving at least one of those two payments. Conditioning on
a later order could change the payee distribution.

The [replays](outgoing.json) include a face-11 question on which
7 waits before any payment, then a particular productive sequence,
then one quiet approved pass over all twelve faces. Home 7 starts
at its first face-11 question after the tours. Through its last
question of the pass it counts six questions, five ready answers
and zero personal units on the short example. On the long example
it counts ten questions, nine ready answers and one unit. The
receipt lists each face, recipient and amount and gives the same
three counts for 16. These are possible records. No elapsed time
is assigned to the order between disjoint homes.

**Conditional 2b.** Both listeners took part in the earlier circuits.
These local payments establish a later reading away from the
terminal pair. They leave radiation, propagation speed, independent
range and the fate of a freely prepared pair outside these histories
open.

Run from the repository root with
~~~sh
python -m model.candidate_laws.duet.openwave.flight.outgoing
~~~
