# Can a common speed account for the reciprocal responses?

**One fixed station changes the answer.** Suppose edge 5 has one
position anywhere on either of its two home patches. Every other station
can use either of its patches, even different points on different visits.
Eight comparisons require a flat causal speed of at least $0.4000$ radii
per active write. The first two angular bands give $0.34621$ if their
fitted speed also sets the causal front. That identification, the clock
conversion and the availability of the opening signal all matter. A
one-period head start removes this particular obstruction.

[Readout](support.py) · [Values and input hashes](support.json) ·
[Checks](test_support.py) · [Acquisition](../exchange/bearing_runs.py)

## 1 · What ran

This is a retrospective comparison of the [bearing runs](../exchange/BEARING_PLAN.md).
All 304 L0 Relay preparations ran through release to settlement, with
26–76 active writes. Their acquisition checked opposite legal service
orders and all 20 deliveries. The reader checks the archive and receipts,
rebuilds the complete active commitment from each delivered history and
checks it against all 6,080 seals. Receiver 14 can use the agreed copies
after delivery. Every reading below keeps its **origin** write and edge.
The later delivery clock never supplies a transit time.

On each of 24 source edges, reversing the two initial loads gives unit
currents of opposite signs on write 1. The held probes at 4 and 14
remain in place through write 25. We verify all initial loads and
all gains from the recorded contact words, including zero gains on
every edge on writes 2–25. In each of the 24 pairs the ballots, first
appointments and opening meter readings agree. Later appointment orders
can respond to earlier readings. These are controlled preparations,
including common meter errors within the sweep. They give no independent
sample size of 48 for a noise test.

## 2a · A response measured on both arms

For a launch at $i$ take half the positive minus negative electric close
at $j$ on write $k$. Count each shared close once. Across the $24^2$
ordered pairs admitting both launches the maximum discrepancy on
interchanging $i,j$ is $6.00\times10^{-15}$ through 25. The first
absolute shift above $10^{-9}$ is unchanged at $10^{-7}$ or $10^{-11}$.
Of 276 distinct unordered pairs, 240 respond both ways. These are
reversed experiments. An [actual return to the sender](PLAN.md) uses
a separate preparation.

We recover the angular Gram matrix from the paired **imaginary triplet**
readings on writes 2 and 3 using the [angular inversion](../exchange/DEPTH.md).
The largest departure from the regular values is $7.17\times10^{-15}$ or
less. For the geometry comparison use the exact round idealization and
the delivered face incidence. No midpoint or radius enters the response
measurement. Chords below are in units of the unknown radius $R$.

| Midpoint chord | Example from edge 0 to | First write | Shift there | Reciprocal pairs | Minimum seam chord | Minimum home-union chord |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 1 | self | 0 | 0 |
| 0.6180 | 1 | 2 | −0.132854 | 42 | 0 | 0 |
| 1 | 3 | 2 | −0.132854 | 36 | 0 | 0 |
| 1.1756 | 21 | 3 | +0.017713 | 36 | 0.9739 | 0 |
| 1.4142 | 18 | none through 25 | — | 36 | 0.9739 | 0 |
| 1.6180 | 19 | 3 | −0.017713 | 36 | 1.0515 | 0 |
| 1.7321 | 12 | 3 | +0.017713 | 36 | 1.0515 | 0.9739 |
| 1.9021 | 10 | 4 | −0.004723 | 42 | 1.7013 | 0.9739 |
| 2 | 9 | 4 | +0.009447 | 12 | 1.7013 | 1.0515 |

The example is a directed measurement. The count includes only pairs
with both launch settings available. For example, edge 3 can receive
but cannot launch in this panel. The silent class lies closer than the
antipode, so a silent meter cannot supply a lower distance bound.

## 2b · Which clocks and speed?

Let $P$ denote a common stationary boundary period assigned to one active
origin write, whose reference modular duration is $\pi/(6\ln 3)$. Put
$u=cP/R$. The two-band comparison assumes the registered action,
linearization, principal frequency branch and unit round angular scale.
For the two measured positive eigenvalues take
$\omega_j=2\arcsin\sqrt{\lambda_j/30}$ and fit
$\omega_j^2=\mu^2+u^2 j(j+1)$ for $j=1,2$.
This gives $u=0.3462092141$. **Using this as the limiting signal speed
is an extra hypothesis.** A sharp unit pulse also excites other bands.
The records here supply neither an independent physical ruler nor a
calibration of the front by the two lowest bands.

Assume each station has the same stationary clock offset across its send
and receive preparations. Assume the sign is first available at the
beginning of write 1 and a changed close is available by the end of
write $k$. In a static flat ball a lower chord bound $d$ in radius units
then requires both $d/u\le k+b-a$ and $d/u\le k+a-b$, where $a,b$
are station offsets in periods. Thus $d\le ku$, allowing the full first
period and arbitrary delays. This uses the [offset cancellation](../Timing.lean)
with both allowances $k-1$. It needs one common geometry across trials,
including the changed source ballots. The archive does not prove that
different initializations had no earlier physical preparation.

Use the projected midpoint, the full closed seam arc, or the union of
both adjacent spherical triangles. For each possible pair of triangles
or arcs, common corners give distance zero. Otherwise let $p=1/\sqrt5$.
If all cross dot products are negative, the largest is $-p$ and radial
projection can only decrease it. If the maximum is positive, remove
corners with no positive pairing, since their inclusion decreases the
numerator and increases the norm at a positive optimum. One remaining
positive pairing gives maximum $p$. Two in one row or column give
$p\sqrt{2/(1+p)}$ at the midpoint. Three give the same maximum by
the [two-edge inequality](../echo/PATCH.md). The code checks that these
cases exhaust the diagram. Chord $d=\sqrt{2-2\max\cos\theta}$ follows.
Numerical thresholds below are rounded to the nearest displayed value.

| Support allowed | Conflicts among 240 pairs at fitted speed | Necessary flat $u$ | If prepared one period earlier |
|---|---:|---:|---:|
| Midpoints | 198 | ≥ 0.57735 | ≥ 0.43301 |
| Anywhere on the seam | 126 | ≥ 0.42533 | ≥ 0.34026 |
| Anywhere on either home, separately per pair | 0 | ≥ 0.32464 | ≥ 0.24348 |
| Same point at edge 5 across comparisons, any home points elsewhere | joint test | ≥ 0.40000 | ≥ 0.31235 |

## Why one common point suffices

Edge 5 joins homes 1 and 5. Its corners are 1 and 5 as well. Write
its fixed unit location as $x=a v_1+b v_5+z v_A$, with nonnegative
coefficients and third corner $A=0$ or $9$. Choose one row according
to this location. Both targets in each row have reciprocal measured
shifts on the named writes.

| $A$ | Larger coefficient | Target by 3 | Target by 4 |
|---:|---|---:|---:|
| 0 | $a$ | 10 | 9 |
| 0 | $b$ | 24 | 15 |
| 9 | $a$ | 13 | 12 |
| 9 | $b$ | 23 | 25 |

For $a\ge b$, write the first two terms as
$(a-b)v_1+b(v_1+v_5)$, and interchange 1 and 5 for the other case.
Each term has nonpositive dot product with every corner of both
target unions. This is checked directly against the recovered diagram.
On the write-3 target only one corner has positive dot product with
$v_A$, equal to $p$. Its coefficient in any unit direction on its
triangle is at most one, since within a face all dot products are
positive. On the write-4 target all corners have dot product at most
$-p$ with $v_A$, and coefficients of a unit direction sum to at least
one. Consequently the two squared lower chord bounds are $2-2pz$ and
$2+2pz$. For every possible fixed point,

$$
4 \le (3u)^2+(4u)^2,\qquad u\ge 2/5.
$$

Only eight reversed edge pairs enter this argument. The other stations
may change location inside their allowed patches because each inequality
applies to every point on the target. Their clock offsets must still
match across send and receive trials. If edge 5 itself
can use different positions across comparisons, its $z$ and even its
row can change. That alternative survives the separate pair bounds.

## Conditional consequence for gravity

Adopt the [static spherical optical hypotheses](../OPTICAL.md) with
nonnegative enclosed mass, positive lapse, no trapped surface and
boundary lapse one. A chord is bounded above by $ku\max N$. The same
sum of squares gives $\max N\ge0.4/u=1.15537$. With the static Einstein
equations the lapse must decrease somewhere, requiring radial pressure
below minus a third of the mean interior density there. With the radial
null energy condition the necessary boundary compactness is
$C=2Gm(R)/R\ge 1-(u/0.4)^2=0.25087$ in units $c=1$.
If density is also nonnegative and nonincreasing outwards, write
$h=\sqrt{(1-C)/C}$. Inverting the optical comparison for each leg gives

$$
4\le\sum_{k=3,4}[2h\sinh(ku/(2h))]^2,
$$

or $C\gtrsim0.68673$. These are requirements on this interpretation.
The experiments measure no interior mass or pressure. A faster front,
earlier availability, shifting stations, or a different clock calibration
can change the implication.

## Can one noisy delivered history see the shift?

On the 256 separate starts give receiver 14 the launch edge, hide its
sign, and read only the closes on the specified mask. Use the paired
half-differences $H$ as templates with numerical zeros removed.
Choose the sign of $\sum H X/3$ for readings $X$ of variance three.
For the first two masks use only slots whose shortest permitted chord
exceeds $ku$ **with aligned clocks**. The last mask is a sensitivity
control using all held closes except the launch edge.

| Mask | Correct signs | Expected under calibrated means | One-sided chance tail | Log likelihood gain over zero |
|---|---:|---:|---:|---:|
| Midpoint | 155/256 | 58.92% | 0.000445 | 5.038 |
| Seam | 132/256 | 51.19% | 0.331 | −0.037 |
| Full off-source | 249/256 | 97.04% | $1.17\times10^{-64}$ | 461.566 |

These are retrospective, overlapping comparisons on independent starts.
The seam result is unresolved. The joint bound relies on controlled
paired histories. No claim of discovering a faster front in a single
noisy history follows from the offset cancellation.
