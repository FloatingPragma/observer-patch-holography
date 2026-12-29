# Two changes can look like one of the opposite sign

On Level 5, register 1942 was ready to pay side 2 instead
of side 0. On the Level 202 chart, 65174 gave the same
reading. Both **two steps forward** and **one step back**
would explain it. The surrounding books required two
forward steps. Both registers then paid just once through
side 2, as predicted.

This is [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. The comparison extends the
[passage experiment](README.md) with a test for a change
that moves intact. [Plan](LIFT_PLAN.md) · [Reader](lift.py) ·
[Forecast and separation test](coincidence.py) · [New
openings](three_run.py) · [First panel](three.json.gz) ·
[Larger panel](wider.json.gz)

## 2a · Reconstructing a signed count

At a supplied comparison endpoint ask each register for
its last paid side and how many receipts followed that
payment. The next door follows the last side cyclically.
In these preparations the sender uses all its spendable
units and can receive at most three before sending again.
The trailing receipt count therefore gives the spendable
units. The panel uses no service divisions inside the
prefix. It needs a first issue at every register.

Within each parity and stripe take the most frequent
pair of readings as the ordinary one. Require a unique
winner. This calibration assumes ordinary traffic
dominates each group. The panel gets no launch site,
sign, initial directions, mode label or second run.
Below, a local change is measured against this calibration.
The calculation treats the exterior as ordinary. That
requires a containment check.

For the first test use the [original books](passage.json.gz)
at comparisons four and eight. The panel recovered every
position and sign in 120 positive and 120 negative
readings. The 72 blank panels gave no changes. With
opposite launches 72 panels gave two separate signs and
24 gave none after cancellation. Both cases had zero
signed total. All 24 incomplete launches tested at four
on Level 202 failed the finite count test. This includes
preparations that fooled the short detector. The selected
radius contains every possible difference for those
incomplete launches at four.

## 2b · Testing predictions at other stations

Use the [new preparations](LIFT_PLAN.md#fresh-experiments-with-coincident-changes)
and read the panel at four. Forecast the subsequent issue
lists from its readings. The transfer below advances the
signed counts. The ordinary traffic is the measured
two-visit repeat. On the initial panels all 10,896 later
lists through comparison eight on Level 5 and sixteen on
the Level 202 windows agreed, including empty lists.
Of these, **894** differed from the ordinary traffic.
This is the count that distinguishes the forecast from
simply repeating the undisturbed pattern.
These are lists at specified opportunities within 24
openings, with three rotations and two priority orders.
They describe deterministic comparisons.

In B, at the position (−2,−1), the ordinary first side was
0 and the ordinary payment count was two. The previous
signed advance was two and the next was one. Thus the
predicted payment count was $2+1-2=1$. Substituting
minus one for the previous advance gives four, more
than three doors allow. At four and eight the whole panel
resolved all 24 double readings. In the unrotated chart
these include 1942 and 65174 above. All 24 next issues
used side 2 alone. Eighteen fall inside the forecast
above. The remaining six use one further transfer from
the original Level 5 books after comparison eight.

**Where the panel failed.** Repeat the reconstruction
every two transfers from four. Of 120 readings, 108
recovered the expected signed total on both parities,
minus three in A and plus three in B. In A the final
12 panels had no finite solution when padded with
ordinary readings beyond the panel. The forecast placed
one changed intake at (−3,−6) on Level 5 and (−5,−10)
on Level 202, one ring outside the respective panels.

Keep that failure. Read through radius six on Level 5
and ten on Level 202. On Level 202 also extend the
regular preparation from radius 25 to 26 so the extra
readers have the same protection from the boundary.
Every original prefix through the comparison agreed.
All 120 larger panels gave the predicted totals.
On an unknown exterior, a failed test alone cannot
exclude a pattern beyond the instrument.

## 1 · A necessary condition for compact motion

Work on a regular honeycomb of contacts without sources
or collectors in the region of comparison. Compare two
runs using the same service. Assume their local differences
in stock and door are supported on finitely many stations.
Require the differences of issued counts during the test
to have finite support too. A finite regular region suffices
when these data and their affected contacts extend by zero.
Past journal entries may remain distinguishable.

Let $h$ be the ordinary first door at the current cut,
$q$ the shortest signed change in that door and $d$ the
change in spendable units. Use the [cyclic vectors](README.md)
$F_h(p)$, allowing arbitrary integer arguments. Write
$I_h(p)$ for incoming counts after sending the vector at
every station down its contacts. A signed list of length
$p_x$ at each station accounts for the difference when

$$
p=q\pmod 3,\qquad d=I_h(p)-p.
$$

Put $p=q+3k$. Each full turn adds one delivery to each
neighbour. With adjacency operator $A$ the equations become

$$
K=d+q-I_h(q)=(A-3I)k.
$$

**Claim.** If the residual $K$ at a later cut is a nonzero
lattice translation of its earlier pattern, there is a
unique finitely supported integer solution. This applies
when a local difference returns translated against the
same translated background. Translation must preserve
the contact chart. A return in place gives no such test.

To prove the claim, let $c$ and $c+e$ be the issued counts
in the two runs in an intervening step. At the next cut the
shortest door change is $q'=q+e-3w$ for integer full turns
$w$. Concatenating the cyclic lists gives

$$
I_{h+c}(q')=I_h(q)+I_{h+q}(c+e)-I_h(c)-Aw.
$$

The stock change gains the difference of those two deliveries
and loses $e$. Hence $K'=K+(A-3I)w$. Summing to the later cut,
with $T$ the translation and $W$ the sum of the turns, yields

$$
(T-I)K=(A-3I)W.
$$

Sum along each translation orbit. The left side vanishes.
The orbit sums of $W$ are therefore harmonic on the quotient
contact graph, with repeated edges counted. This graph is
connected and infinite because a single nonzero translation
removes only one of the two lattice directions. A finitely
supported harmonic function there is zero. A strictly positive
maximum or a strictly negative minimum would propagate to
every neighbour. Thus each orbit sum of $W$ vanishes.
Taking successive partial sums along each orbit gives a
finite integer $k$ with $W=(T-I)k$. Translation commutes
with adjacency. Cancel $T-I$ on finitely supported functions
to obtain the claim. The same maximum argument on the
original graph gives uniqueness.

The condition is necessary. A solution alone gives neither
a sequence of legal payments nor translation. It has a
consequence for [additive stock and door
readings](../../particle_identification/charge/CLASSIFICATION.md).
For every conserved reading in that class, advancing one
door and moving one unit to its neighbour leaves the sum
unchanged. The signed count identity telescopes these
equalities, including backward steps. A compact translating
difference of this kind therefore carries **zero difference
of every such conserved reading** in the regular region.
This does not decide the response to an independently
reversed field, a charge measured with a surrounding field
outside the region or a reading of the retained history.
A [finite extent test](ENCLOSURE.md) removes the
requirement that the moving pattern repeat its shape.

### A finite integer test

Use the height $H(a,b)=3a-b$. At a highest site of the
support of $k$, the highest neighbour sees no other site of
that support. Its residual is nonzero. The same argument
applies at a minimum and with coordinates exchanged.
Thus if $M$ bounds both absolute heights on the support of
$K$, it bounds them on the support of $k$ too. Inverting
the two linear forms gives $|a|,|b|\le M/2$ there.

Visit this square in decreasing height. The equation at
each site's highest neighbour gives the unknown at that
site from strictly higher values. Check every equation,
including the exterior, after the sweep. If the check
fails, no finite solution was possible. The reader also
checks the total by a separate weighted sum. With
$f(a,b)=a^2-ab+b^2$, the three unit steps sum to zero
and $(A-3I)f=3$. Symmetry gives

$$
\sum_x p_x=\sum_x q_x+\sum_x f(x)K_x.
$$

### Do the changes stay bound?

Assume again the traffic used in the experiments. All
spendable units are on the sending parity, and a visit
pays all of them. On the other parity $d=0$. Summing
$d=I_h(p)-p$ over that parity gives equal signed totals
on the two parities. After a step the updated count
on the sending parity is $p+d=I_h(p)$. The other count
stays fixed. This proves conservation of the common
signed total. It measures an advance relative to a
calibration, without assigning charge to a stock unit.

Equivalently, a station sends its signed count through
the ordinary ending door and its successors, or backwards
from the preceding door for a negative count. At a shared
destination add the arriving signs. The sum of absolute
counts cannot increase in this transfer. Opposite signs
at one destination cancel. Like signs at a shared station
use successive sides, so treating them as copies of the
same single route can fail.

Test two like signs at a shared station, with no other
markers on that step. Test three together separately.
Use all 32 repeating first-side choices in the
[specified family](README.md), four phases, two stripes
and both signs. The 512 cases of each size concern the
transfer recurrence. Some starting counts may require
an unavailable preparation.

| Last shared station after this many transfers | Two | Three |
| ---: | ---: | ---: |
| 0 | 464 | 336 |
| 2 | 40 | 64 |
| 3 | 8 | 48 |
| 4 | 0 | 16 |
| 5 | 0 | 8 |
| 6 | 0 | 16 |
| 7 | 0 | 8 |
| 8 | 0 | 8 |
| 9 | 0 | 8 |

In every case the calculation finds a later repeat of the
entire signed configuration up to translation, preserving
the phase and stripe. All steps from the start of that
repeat through its return have distinct positions.
Determinism and translation symmetry therefore exclude
any later meeting. The loop limit is a failure condition
if no repeat is found. Separation does not require the
distances to grow. Singles can travel side by side forever
without sharing another station.

This rules out persistent binding **by repeated joint
dispatch** for the listed isolated meetings. It leaves
open larger groups, three signs that never meet all
together, traffic with reserves, other backgrounds and
modes extending beyond a local region. It identifies
neither an electron nor a mass. A [further calculation](ROUTES.md)
removes the limit on group size for these two stripes.
[Four stripes](PROBE.md) give a stationary exception.

## Replay

Run `python lift.py` and `python coincidence.py` here.
Regenerate the two new archives in the native environment
with `python three_run.py` and `python three_run.py --wide`.
Both repeat the reverse work and window checks of the
[original experiment](README.md). The forecast reader
checks the SHA-256 of both uncompressed archives.
