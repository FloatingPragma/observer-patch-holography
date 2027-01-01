# Measuring the separation of two images on 18's clock

**2a and 2b · Bounded Level 202, seed 1477, q97.** Observer
18 receives a signal from 7 and then one from 20. Redistributing
the same six grants changes where the first signal enters. Can
18 put an angle on the change using measurements at those very
receipts?

Four observers can do this in units of **paid work**. At the
largest budget they recover the same three-dimensional arrangement
of directions on both source preparations. The first arrival
changes direction within it. A separate experiment must establish
whether optical bearings follow these work angles.

| Grants at 5, 12, 25 | Target at 18 | Reference at 18 | Work angle to the reference axis at target arrival |
|---|---|---|---:|
| 3, 3, 0 | From 7 at 54 | From 9 at 58 | 78.144° |
| 4, 1, 1 | From 35 at 56 | From 9 at 58 | 75.513° |

The two angles use the named contact 9 as the reference axis
in the local work frame. The [original pair](../README.md)
fixes the contact identities. The [later comparison](TRANSFER.md)
tests whether this frame transfers to the actual reference receipt.
The table describes the first pair. A displacement that persists
under continued illumination would be a different finding.

Observer 18 can also [predict all six ranges from its own book](LOCAL.md).
For changes caused by purchases elsewhere, the three counts have
only two independent components. The direction of the angular shift
survives this restriction. [Pooling 18 and 9](joint/README.md)
gives three outside responses and predicts [clock differences](joint/CLOCKS.md)
for another payment on the same route.

## Predicting three distances before reading them

On fresh copies of each incoming event, 18, 7, 35 and 9 each buy
$q$ extra units separately. Ordinary repair clears the remainder.
Keep an unmodified copy for the original two signals. Subtract
the blank and divide the additional issues of $i$ when $j$ buys
by $3q$ to get $H_{ij}$. Use the [earlier work
instrument](RADIAL.md) with squared range
$D_{ij}=H_{ii}+H_{jj}-H_{ij}-H_{ji}$. Each buyer and reader
can compare its own issue counts. The blank cancels. The
laboratory supplies the copies, funding and end of each sale.

A first [survey](PLAN.md) found a local frame on all three
preparations. Then we [fixed a second prediction](RESERVE.md)
before doubling the budget to 5,760. Write $r_i=D_{18,i}$ for
the three radial readings. The three working contacts at 18
imply a common [large-budget relation](RADIAL.md). For distinct
neighbours $i,j,k$ use

$$
 \widehat D_{ij}=2r_i+2r_j-1-r_k .
$$

The forecast tolerance was six counts in units of $1/17280$.
Only the radial measurements entered the predictions. The
table gives squared ranges times 17,280, on **each** preparation.

| Pair | Predicted | Recorded | Difference |
|---|---:|---:|---:|
| 7, 35 | 17,515 | 17,516 | +1 |
| 7, 9 | 18,931 | 18,931 | 0 |
| 35, 9 | 17,515 | 17,513 | −2 |

All nine comparisons passed, including the routed replacement
of the first preparation. This is a deterministic control.
The [held records](held.json.gz) reproduce the same three radial
readings 11,913, 11,441 and 11,913 on the indicated scale.

The symmetric matrix $M_{ij}=(r_i+r_j-D_{ij})/2$ is positive
definite. Three independent vectors with this matrix of dot
products are unique up to rotation and reflection. The two
cosines are $M_{i9}/\sqrt{r_i r_9}$ for $i=7,35$. Even allowing
the full forecast error on both transverse readings leaves 35
closer in angle to 9. A [second proof](PATCH.md) recovers this
ordering in the limiting instrument from just 309 contacts paid
both ways on every arm, over all allowed passive extensions.
This local construction says nothing about the dimension of a
single embedding of every home.

## The timing comparison on the same flight

The first path on the 3,3,0 preparation begins
$7,16,7,18,9,18,7,0,7$. Label transfers by their order **on
this one moving unit** starting at 1. It returns to 18 from 35
on transfer 29. The labels identify events. They carry no duration.

| Observer | Receipt positions | Two consecutive gaps |
|---|---|---|
| 18 | 3, 5, 29 on credits 54, 55, 56 | $X,Y$ |
| 7 | 2, 6, 8 | $Z,W$ |

Translate intervals to comparable additive durations on this
one chain, preserving the matched endpoints and assigning
positive duration to each flight. Then $Z>X$ and $Y>W$ by
strict containment. Thus at least one of the two clocks must
assign unequal durations to consecutive receipts. Two different
constant rates per credit cannot resolve the conflict. Arbitrary
nonnegative waits are allowed.

Suppose additionally that the work lengths give lower bounds
on travel durations after a common conversion. This includes
a lower bound for the whole path from 7 at transfer 8 to 35 at
28. In these units,

$$
 (Y-X)+(Z-W)\ \ge\ 3\sqrt{r_7}+\sqrt{r_{35}}+\sqrt{D_{7,35}} .
$$

Indeed $Z-X$ includes two crossings between 7 and 18.
$Y-W$ includes the crossing from 18 to 7, the path to 35 and
the last crossing to 18. One crossing occurs in both differences.
The forecast interval for the **right side** was 4.31121 to
4.31157 using the measured radial values and reserved tolerance.
The transverse measurement gives 4.311419 to six decimal places.
This is a threshold an independent clock test must meet. The
left side has no physical calibration here.

## A change in the apparatus can reverse the answer

Operate the [two circuits](PLAN.md) on matched copies at the
same receipt, holding outside service. The first 720 units at
18 include the incoming unit. All twelve stations end with one
unit each. On copies of that preparation admit 720 units at
58 or 60. The increases of 18's receipt count are

| Working circuit | 58 buys | 60 buys |
|---|---:|---:|
| First | 6 | 21 |
| Second | 21 | 6 |

Both orders repeat on every arm. Every station completes whole
turns in the second batch. Each turn pays both neighbours once
and one outside receiver once. Hence the turns $x$ satisfy
$3x_i-x_{i-1}-x_{i+1}=720$ at the buyer and zero elsewhere.
The measured half-cycle from the buyer is 322, 123, 47, 18,
7, 3, 2 turns. Even separate strictly decreasing conversions of
the two sets of receipt counts would rank the same two distances
oppositely. This is why the ordinary and restricted surveys must
retain their apparatus labels.

## A test of the particle interpretation

All three pairwise dot products in the measured frame are
positive. Suppose a free projectile comes straight in along one
of the three axes, strikes a target at rest, and the only
products travel out along the other two. Project the momenta
onto the first outward axis. The incoming projection is negative
and both outgoing projections are positive. Momentum cannot
balance. A separate recoil, other directions or a different
angular instrument would be required. The records contain no
identified two-body collision. The [reciprocal launch test](../../../../../../../../../../../../../../../../../../../../../../cut_variance/nested_sources/annular_balance/motion_and_light/RECIPROCAL.md)
needs an independent choice of free tracks and a repeatable
preparation at each station.

## Replay

Run **python3 -IBS read.py** for the [original](sky.json.gz)
and [held](held.json.gz) purchases, **python3 -IBS radial.py**
for the radial comparison and the bounds on prior contacts, and
**python3 -IBS transfer.py** for the later receipts. The [reader](read.py)
uses local words at the four working stations, directed counts
for their peers and full signed histories for the restricted
experiments. Run **python3 -IBu acquire.py** in the native build
with NumPy to [repeat both orders](acquire.py).
