# Locating a clock from three return frequencies

**One sender can locate a stationary triplet anywhere outside its
own four-home neighbourhood.** Three probabilities suffice. An
independent gate also gets the location right. Its predictions for
the sender's three mean times miss by at most 0.0084 ticks. The
[order of the two names](REVERSAL.md) distinguishes the explanations.

[Integer calculation](locate.py) · [Certified readings](reciprocal.json)
· [Forward calculation](bounds.py) · [Backward check](reciprocal.py)
· [Clock comparison](THERMAL.md)

## 2a · One local list

Use [Duet L0](../../SPEC.md) with single loads and blank seams. Put
one spare half at 0. At one of the 16 homes other than 0 and its
neighbours prepare the lower triplet with weights proportional to
$(1,e^{-1/16},e^{-1/16})$ in score order. Use upper hands elsewhere.
These are supplied preparations. At the first successful departure
from 0 record the receiving neighbour $i$. Stop on the first payment
back to 0. Keep every launch, including paths that miss the triplet.
Count 0's ready answers after launch through receipt. Start each
trial afresh and ignore all earlier answers.

For each $i=1,4,6$ ask how often **that same neighbour** brought
the half back. Subtract $19/30$ from each probability. Match this
triple to the nearest multiple of one of the shapes below. Keep
the names in order. The combinations in the table generate the
other locations by permuting the ports according to the contacts.

| Triplet | Links from 0 | Same-port shape $s$ | Clock coefficients $a$ | Locations |
|---|---:|---|---|---:|
| 2 | 2 | 194, 128, 18 | −103, 64, 39 | 6 |
| 9 | 3 | 18, 8, 14 | −21, 4, 17 | 6 |
| 18 | 4 | 14, 14, 6 | −3, −3, 6 | 3 |
| 13 | 5 | 6, 6, 6 | 0, 0, 0 | 1 |

At 2, for instance, the three probabilities are 0.63989016,
0.63765954 and 0.63394169. With the location inferred, reserve the
clock as an independent observable. The means on the three lists are
**546.04094, 555.88156 and 554.40843** ticks. If the launch name
is dropped their mean is 552.11031 at **every** location.

These are finite predictions of the original lottery. The
[earlier 512 trips](ENDPOINT.md) used all upper hands. They cannot
serve as measurements of the new preparation.

## 1 · Why the integers appear

Use the [recovered map](FORCED.md) as a calibration from a separate
preparation on the same fixed contacts. In the independent control
the directed transfer weight is $w=2zd^2$ on ordinary links and
$w\omega/d$ on links at the triplet. Here $d,\omega,z$ are the
[upper, lower and price factors](THERMAL.md). Let $G$ invert the
unit-weight graph Laplacian with row and column 0 deleted. Let $E$
select the three launch columns of the identity. The columns of $B$
are $e_j-e_b$ for neighbours $j$ of the triplet home $b$. Define
$J$ as the all-ones three by three matrix. Integer multiplication
with $60G$ verifies

$$
 E^\top G E=B^\top G B=(27I+11J)/60,\qquad
 E^\top G\mathbf1=(19/3)\mathbf1.
$$

Set $T=60 E^\top G B$. Each row and column sums to zero.
With $\alpha=1-\omega/d$ and $c=\alpha/(1-9\alpha/20)$, the inverse
of $G^{-1}-\alpha B B^\top$ seen from the ports is

$$
 E^\top G + (c/60) T B^\top G.
$$

Multiply on the right by the proposed system to check this. The
component along the all-ones vector drops out because $TJ=0$.
Apply this result to the three terminal rewards $E$ and to the
constant ready reward $(165d/w)\mathbf1$. In the scalar control,

$$
 P_{ii}=19/30+c\,s_i/3600,\qquad
 \mathbb E[N\mid i]=(165d/w)(19/3+c\,a_i/180),
$$

where $s=\mathrm{diag}(TT^\top)$ and $a=3T B^\top G\mathbf1$.
Location needs no value for $c$. The independent clock forecast
uses the single-question calibration $c=0.12150222437\ldots$.
Across all 48 entries the maximum absolute errors against Duet are
below 0.00000921 in probability and 0.0084 ticks. Memory makes the
scalar equalities inexact.

## Resolution and alternatives

For a measured triple $x$ after subtraction, the maximum absolute
error of its best fit to a line of shape $s$ is

$$
 e_s(x)=\max_{i<j}|s_i x_j-s_j x_i|/(s_i+s_j).
$$

Indeed, all three intervals $[(x_i-e)/s_i,(x_i+e)/s_i]$ for the
unknown multiplier must intersect. Pairwise intersection suffices.
This score changes by at most the largest error in the three inputs.
For every certified Duet triple the right home beats every competitor
by more than 0.00005914. Each decimal input has error below
$5\times10^{-18}$. Thus even **0.000029 additional absolute error
per probability** leaves the decision unchanged. This is a sufficient
precision requirement, with no assertion that a short run meets it.

Alternatively compare the three mean times alone against the
certified Duet table. Any two locations differ by more than 0.35357
ticks in at least one entry. Errors of at most 0.17 ticks per mean
suffice. A different experiment with only upper hands gives the same
three frequencies and times at every proposed location. The zero
contrast is ambiguous. Uncalibrated contacts, more triplets or an
unknown preparation fall outside the uniqueness result.

## 2b · What the location means

The sender identifies a home on a measured contact map. With the
[angular calibration](../../README.md#how-two-bearings-give-depth)
the name also supplies a bearing. The reach in links has no
independent conversion to proper distance. The source hand remains
at its home, and each arrival identifies the same freely moving
reserve half. This separates the stationary preparation from the
traveller. Moving the triplet keeps the price ledger fixed and
changes the local score distribution. An independent measurement
linking that change to gravitating stress is open.

The [clocks and echoes proposition](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1873)
needs physical ranges and calibrated signals. The
[source clock comparison](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean#L10)
needs rates on identified worldlines. Here local payment rates already
predict almost the whole shift. The comparison leaves proper delay,
bending of a light signal and the source calibration open on OW-27.
The half carries neither an identified transverse electromagnetic
signal nor a demonstrated limiting speed for OW-21 and OW-29.
