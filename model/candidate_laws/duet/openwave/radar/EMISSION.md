# Do two receipts point in opposite directions?

**At a 3–4 cancellation, two neutral payments need not be back to
back.** On the contact sphere, half the direction pairs are opposite.
Accounting for listener readiness gives each pair equal expected
weight. Even without that correction, the opposite share among
double payments is between .3740 and .6260. In the earlier curved
chart none of the four pairs is exactly opposite.

[Calculation](emission.py) · [Duet](../../candidate.py) ·
[Contact chart](KICK.md) · [Previous two-listener test](AFTER_PAIR.md)

## 2a · A mark on each sender's own clock

Begin with blank edges and upper hands $e_4$. Put sign $s$ at 0,
its opposite at 2, singles elsewhere. Give 0, 2, 3 and 4 reserve
3.5 and all others 3. Prepare the approved moves 0→4 and 2→3,
then the strict meeting on 3–4. Each sign has two ready replies
through cancellation. This prefix is controlled. The claims below
allow either sign, either final setting and every detector answer
of positive probability. Release to the ordinary lottery immediately
after the shared meeting. Allow comparisons to continue beyond face
stability.

Each of 4 and 3 starts a local count of ready replies after the
meeting. At the **first** outward reserve question to a neighbour
other than the meeting partner, with the sender above the floor
and answering ready, mark the destination and the sender's count.
The receiver records whether a half unit arrived, $Y=1$ on receipt,
**zero on a wait**. Keep every earlier question. The homes compare
the two marks by matching reports to the same meeting. This is a
pair of stopping rules without a time coincidence window.

The destinations are $(0,7)$ from 4 and $(2,8)$ from 3. The law
offers one equally weighted reserve slot in each outgoing direction.
The price and the sender's ready probability are independent of
which external neighbour is offered, given the earlier records.
Consequently the destination at a mark is a fair binary choice.
The marks are distinct. Even given the first mark, its payment and
the intervening history, the remaining mark has a fair destination.
Applying this argument in either order gives probability $1/4$ per
cell, including after conditioning on any fixed preparation record.
Selecting on later delays or on completed payments could change this.

**Both marks occur almost surely.** The opening total is 64 units.
After cancellation every load is single, edge cost is 3 and reserves
sum to 61. Only face 0 is productive. Its one-unit release leaves
edge cost 2 with every face stable. The checker follows all five
possible recipients. Reserve transfers move existing budget. Thus
at least one spare half exists at all times and all prices are at
most 5. Every approval has probability at least $e^{-5/16}$ per
participant. From any history route one spare half along at most
five contacts to a chosen sender and then offer the marked transfer.
The chance of following that finite sequence is bounded below
uniformly by a positive constant. Repeating this bound implies
eventual marking. The proof uses proposal counts only to establish
termination.

## 2b · Which directions are opposite?

Use the contact graph recovered from the [archived first release](../frames/launch.json.gz).
Its [Gram matrix](registration.py) has entries
$1,\sqrt5/3,1/3,-1/3,-\sqrt5/3,-1$ in order of contact distance.
Write $n_i$ for any unit-vector realization. Supply the convention
$p_i=(\sqrt k\,n_i,\sqrt{1-k})$ with $k=1$ for the surface, or
$k=3/4$ for the [earlier rim reconstruction](../frames/CHART.md).
At each endpoint take the unit geodesic tangent toward the listener.
Transport it along the short arc to the normalized midpoint of
$p_4,p_3$. This is an angular convention. Neither a rest frame nor a
momentum measurement follows from the records.

Put $r=1-k+k\sqrt5/3$. Two neighbours of the same home are two
contacts apart. Their local tangent cosine is therefore
$c=(1-2k/3-r^2)/(1-r^2)$. In midpoint coordinates the four unit
directions can be written

$$
 (c,\pm b,h),\quad (-c,\pm b,h),\qquad
 b^2=(1-c)/2,\qquad h^2=(1+c)/2-c^2 .
$$

The first axis points along 4→3. The two listener differences
$n_0-n_7$ and $n_2-n_8$ are identical by their Gram entries and
orthogonal to both endpoints. They fix the second axis, with plus
for 0 and 2. The remaining common component follows by reflection
across the contact bisector. The checker constructs all four
transported vectors and checks their full Gram matrix.

| Convention | Same side 0–2, 7–8 | Crossed 0–8, 7–2 |
|---|---:|---:|
| Surface | $1/2$ | $-1$ |
| Rim | $3/5$ | $-1/\sqrt5-2/5$ |

Under the surface convention, balancing positive weights requires
equal totals on each of two independent opposite pairs. No three
distinct directions can balance. On the rim every ray has the
same positive projection $\sqrt{(3-\sqrt5)/10}$. No positive
combination balances. These exclusions concern this four-direction
detector at zero total momentum.

## 2a · Correct the actual payments

At either mark let $p$ be the listener's ready probability from its
own record immediately before that question. The listener's price
$Q$ and its calibrated local response give

$$
p=e^{-Q/16}\sum_i w_i e^{E_i/16},\qquad
E=(0,1,1,\gamma,\gamma),\quad \gamma=(3+\sqrt5)/2.
$$

This uses the supplied instrument. For 0 and 2 start at the phase
answer left by departure. For 7 and 8 start at $e_4$. Thereafter
all hands stay local. Propagate the [ready or wait filters](../../candidate.py)
on the listener's questions and the local turns on approved quiet
load questions. The $w_i$ are the resulting normalized squared
amplitudes. No terminal tag of 3 or 4 is required.

The listener answers independently of the sender at that question
given the preceding records. Hence $Y/p$ has conditional mean one.
In each cell the expected value of its indicator times
$Y_xY_y/(p_xp_y)$ is exactly **1/4**. Condition first on the history
at the later mark and then average back to the earlier one. This
allows the earlier payment to affect subsequent prices and clocks.

Even without calibration, at a mark the sender has at least 3.5,
so the listener has at most $62-18(3)-3.5=4.5$. Put
$L=e^{-4.5/16}$ and $U=e^{(\gamma-3)/16}$. The raw probability of
each cell with both payments lies in $[L^2/4,U^2/4]$ by the same
successive conditioning. The crossed share given two payments is
between $L^2/(L^2+U^2)$ and its complement.

### Direct check with known prices

On copies choose the positive work-3 branches and terminal tags 4.
Keep either 4 or 0 on both earlier departures. Require the two
directed reserve questions to be first after preparation on all
four involved lists, keeping every refusal. This separate comparison
has equal exposure per cell. In 1,200 lottery slots, 250 touch
each pair and 420 touch their union, with two per prescribed offer.
The match probability per cell is $2(2/420)(2/250)=1/13125$.

Calibrate each ready probability on a load question on a separate
copy. The sender rate is .946369. Untouched listeners have rate
.976410. An earlier tag 0 reduces the rate at 0 and 2 to .902719.
Summing all native reserve answers gives the joint receipt probabilities
conditional on the offered addresses.

| Earlier tags | 0–2 | 0–8 | 7–2 | 7–8 |
|---|---:|---:|---:|---:|
| 4,4 | .853857 | .853857 | .853857 | .853857 |
| 0,0 | .729838 | .789416 | .789416 | .853857 |

Dividing by both listener rates gives the same sender product
throughout. This is a finite instrument calculation on a subset.
The broader stopping rule above includes all releases.

### Sensitivity

Score $+Y_xY_y/(p_xp_y)$ for crossed and its negative otherwise.
The mean is zero. An alternative that makes the second mark cross
with probability $3/4$ preserves both one-direction marginals and
gives mean $1/2$ with unchanged listener response. If each calibrated
rate has uniform relative error at most .01, the score magnitude is
at most $B=(.99L)^{-2}$ and the mean shifts by at most
$\delta=.99^{-2}-1$ since the ideal absolute score has mean one.
With threshold .25, Hoeffding bounds either error by
$\exp[-N(.25-\delta)^2/(2B^2)]$. The bound is below .05 at 365
independent releases. This is a precision target. No such sample
or calibration accuracy is claimed.

**OW-08.** The two marked transfers total at most one unit and can
spend existing reserve. Counting two offers by construction supplies
no multiplicity evidence. The bearings and prices constrain this
receiver interpretation. A bound pair, charge parity, energy in
propagating quanta and two versus three radiation channels remain open.

Run `python -B -m model.candidate_laws.duet.openwave.radar.emission`
from the repository root.
