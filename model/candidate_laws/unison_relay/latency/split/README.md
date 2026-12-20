# Can an intact clock turn between contacts?

**Home 0 still requires almost two periods before it can get its
double back. Home 5 admits a shorter reading.** The difference
arises on the two actual paths of the [intact clock
experiment](../intact/README.md). Both originally gave two periods
when each turn preceded all the contacts in its write.

[Reader](intervals.py) · [Intervals and witness](intervals.json) ·
[Tests](test_intervals.py) · [Conditional Lean bounds](After.lean)

## 1 · Which measurements enter?

This is a retrospective analysis of the same 144 L0 Relay settlements.
It rechecks the [three preparation phases](../intact/receipts.json)
and [fourth phase](../intact/held_receipts.json) against the
[training](../intact/returns.npz) and [withheld](../intact/held.npz)
deliveries. All four enter here. The controls were the initial phase
and the terminal detector uniform. Each decision bracket uses 18
complete runs. We have no independent validation set in this comparison.

Keep each recorded appointment, including those with no load transfer.
Use the delivered offer differences, addresses, slots and reciprocal
words to reconstruct the calibrated pulse and, on a transfer, the
directed link. The pulse and link together count as one instantaneous
operation. Use the same clock frequencies and detectors. Permit a
nonnegative free turn before the first appointment, between
appointments and after the last, separately on each write. Keep the
durations fixed across the four input phases on a given path. One
unit is the reference interval $\pi/(6\ln 3)$ at the origin. These
allocations test possible interpretations of the records. The actual
[law](../../law.py) applies one free turn at the start of each write.

## 2a · Two timing results

### Home 5 admits an earlier return

On 202612444 the double travels 5 → 19 → 5, then 5 → 15 → 10.
The sign at 10 follows neutralization. Here is a second timing
of those same encounters. A dash denotes an appointment where
the hand stays put. The first number in each row precedes the
first contact. Each following number comes after one contact.
The rounded numbers below are for reading only.

| Write | Contacts along the hand | Free turns |
|---|---|---|
| 1 | 5 → 19 | 0.47232625, 0.47232625 |
| 2 | 19 → 5, 5–1, 5–15 | 0.03, 0.03, 0.03, 0.85465250 |
| 3 | 5 → 15, 15 → 10, 10–11, 10–14 | 0.29092494, 0.60907506, 0.03, 0.03, 0.03 |

Fitting two components of the measured contrast gives a witness
with **1.88930501 periods** through the second close and **0.99**
on the third write. The [full precision values](intervals.json)
put all four predictions strictly inside the raw measured brackets.
The [independent check](test_intervals.py) rebuilds the link evolution
and replays the witness with the full five-component detector.
The earlier lower time bound at 5 depends on where the free turns occur.
This fit supplies no worldline or new particle identification.

### Home 0 requires the time before a specific encounter

On 202612393, the double travels 0 → 1 → 0. It moves on to 4
and meets a vacancy. The first appointment on write two is **1–2**.
That contact changes the hand through a pulse while the load stays
at 1. Let $X$ be the full elapsed turn from preparation up to this
contact. Assume at most 6.25 periods over the three writes. Then
either the intact excursion through close two takes over two
periods, or **$X>1.9999131$**. In particular this constrains
the intact duration without having to time the terminal encounter.
The alternatives in this statement matter when converting the
bound to a range.

Three operations commute with the free turn. They are the opening
axial transfer 0 → 1 and two stationary axial pulses on write
three, 0–1 and 4–3. The return transfer 1 → 0 includes an evolved
link. The reader retains it in full. The remaining free intervals
are $L$ between 1–2 and 1 → 0, $Y$ from there until 0 → 4,
$Z$ from there until 4–7 and $W$ until the last close. Thus $Y$
can contain time from both the second and the third write.

To check the inverse, write $p_j$ for the terminal plus threshold
at input phase $j\pi/2$. The complex contrast is
$C=(p_0-p_2)+i(p_3-p_1)$. The detector interferes one component
from each block. The free turn splits the first block into its axial
and transverse projections, and the second block turns by a scalar.
Expanding the five gaps therefore gives

$$
 C(x)=\sum_b c_b \exp(i f_b\cdot x),\quad
 f_{bj}=\frac{\pi}{6}\left(b_j-\frac{3+\sqrt5}{2}\right),
 \qquad b\in\{0,1\}^5.
$$

Here $x=(X,L,Y,Z,W)$. The reader constructs the 32 coefficients
from the directed operations alone. It checks the expansion against
the full detector on additional allocations. These are arithmetic
controls. All measured thresholds come from delivered signs.

At $x_0=(2,0,1,0,0)$ set $d=\partial_Y C(x_0)$ and let
$q=\operatorname{Im}((C-C(x_0))/d)$. The four measured brackets,
each widened by $10^{-9}$, imply $q>-0.000015381$. The other
half of the proof is a bound on every nonnegative allocation
with $X\le 2$ and total at most 6.25,

$$
 q \le -0.2(2-X)+0.023L.
$$

If the intact duration is at most two, $L\le 2-X$. Combining
the inequalities gives the stated bound on $X$.

### How the global bound is checked

Use $r=2-X$ and $s=X+L+Y+Z+W-3$. First set $L$ to zero
while adding its original value to $Y$. The change in $q$ is
at most $L\sum_b |c_b/d||f_{bL}-f_{bY}|<0.023L$ for $L>0$.
At $L=0$ the reader proves $q+0.2r\le0$ on a four-dimensional
box, rejecting regions with $Z+W>1+r+s$ as infeasible.

For each term let $g_b$ denote its frequencies in $(r,Z,W,s)$.
The matrix $H_{ij}=\sum_b|c_b/d||g_{bi}g_{bj}|$ dominates every
second partial in absolute value. On a box with half-widths $h$,
bound the objective by its centre value plus the absolute linear
term and $h^T H h/2$. Subdivide any unresolved box. Near the origin,
where the upper bound is attained, check that the first three partials
are negative throughout the box of radius $1/32$. On the $s$-axis the
first derivative vanishes at the origin by the definition of $d$.
A third derivative bound keeps the second derivative negative there.
These checks use 144-bit interval arithmetic. The split direction
affects speed only. The [certificate](intervals.json) visited 2,591
boxes to depth 33 without an unresolved region.

## 2b · What does this cost in optical travel time?

Use the [static proper-time interpretation](../../elapsed/GRAVITY.md).
The two periods start and end at 0, with the intact double at 1
at the intermediate close. Assume a causal trajectory in that metric,
an upper lapse $M\ge 1$ relative to the wall, and a clock reading
proper duration through the second close. Retain the total turn
limit of 6.25. No common station time zero is needed.

* **Using the closes.** For $M=1$ the optical distance to the
  first close is below 0.009322 wall periods by the round-trip
  inequality. An independently established distance of at least
  one third would imply $M>1.06061$.
* **Using the later stationary pulse.** Suppose 1–2 occurs
  at a point from which the remaining optical time to 0 is
  at least $D$. Then $X\le M(2-D)$ and $X+L\le 2M$. Together with
  the contrast comparison, these imply

$$
 0.177 M D\le 0.000015381+0.4(M-1).
$$

For $X>2$ the first timing inequality suffices on its own.
At $M=1$ the remaining optical distance is **below 0.000087**
wall periods. An independent $D\ge1/3$ would require
$M>1.172975$. [Lean](After.lean) checks these implications from
the stated bounds. It takes the interval certificate as an input.

Individual contacts can have a different localization from a
home's close. Even adjacent home patches can touch. The records
do not supply that lower distance, a lapse measurement, or a
relation between the double's stress and gravity. In particular
the [electric pulse comparisons](../range/README.md) give reason
to question a calibration from first electric response to fastest
travel.

## Reproduce from the repository root

~~~sh
python -m model.candidate_laws.unison_relay.latency.split.intervals
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/split
cd Lean
lake env lean -DautoImplicit=false ../model/candidate_laws/unison_relay/latency/split/After.lean
~~~
