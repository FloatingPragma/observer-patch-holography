# Can a single charge get far ahead of the other eight?

**A substantial distant arrival needs earlier company in each of three
separate intervals.** For example, a 50% charged arrival rate at write
3,000 requires an earlier two-stock report above .00049999 per attempt.
The test allows neutral uppers to move ahead of every charge.

[Certificate and observers](charged_watch.json) · [Calculation](charged_watch.py) ·
[Independent checks](test_charged_watch.py)

## 2a · A terminal reading and two earlier marks

Use the [456 mobile places](front_gap.md) 0…455 from 1557807085 to
1557806862. Keep 1557807087 parked with an upper on N or lower on P,
entering cut 0 or −3 in thirds. These are simulated follow-ups on
Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Release all nine before A, retaining the seven priority visits, every
electric wait and write, fixed faces and zero exterior. Count aligned
continuing records since release. Supply the launches, matching and horizon.
Both [low pairs](free_pair_gap.md) on 446…455 and the
[packed launches](packed_front.md) at 445 qualify. In fact allow any
mixture or coherent sum with the full inventory on 445…455, including
every neutral order, colour and spectator correlation.

Read the **first nonzero charge** X from the left, a positive or a lower.
Ignore vacancies and uppers in finding X. Use terminal reports on fresh
copies only, keeping every attempt.

* At a chosen write n let f count X≤16. The first seventeen holders,
  through 1557807098, need only distinguish nonzero charge from zero.
  This includes partial escape and translation of an intact body.
* On other copies choose a visit uniformly from 1…n and stop immediately
  before it. Use strips **17…158, 159…300, 301…442**. Let p count X
  in one strip with any other mobile stock in that same strip, even
  an upper. Let h count the subset where X shares a link served next
  with another stock in the strip. These require occupancy as well as
  charge. A single stop can score at most one strip.

Then

    f ≤ (n/3) min(p, 2√(p h)) + 3·10⁻¹⁰(n+1).

At 3,000, f≥.5 requires also h>.0000000624. An upper confidence bound
p≤.00000999 would exclude even f≥.01. Use total errors including
preparation, e.g. an uncertainty in p costs 1,000 times as much in the
linear test. The earlier frequencies on the original nine **remain
unmeasured**. The [three-stock bounds](core_flight.md) have different
parking. No probability for a monitored trajectory follows.

## 2a · Partial separation actually occurs on the low pairs

On the **untagged mobile low pairs** start with all 446 places on the
left empty. Register a nonzero charge at 446−d and vacancies on the next
g places to its right. The remaining eight stocks can be anywhere farther
right. All rates are per original attempt, on the same full calendar.

| d | receiver | write | g | N joint rate above | P joint rate above |
|---:|---:|---:|---:|---:|---:|
| 6 | 1557806201 | 18 | 3 | .01054 | .01175 |
| 7 | 1557806203 | 24 | 4 | .00458 | .00511 |
| 430 | 1557807098 | 1460 | 35 | 1.89·10⁻¹³¹ | 2.11·10⁻¹³¹ |

One write earlier each reading has probability zero. Absolute errors
below .005 per arm separate the first row from this control. The last
row has rate at most 2⁻⁴³⁰. It excludes an absolute ban on gaps of 35 vacancies
on that guide, while allowing extremely small tails.

**Derivation.** Read the [two-link probes](open_tail.json) only to
calibrate the unchanged *initial* ten places. Twice `opening_odd` gives
occupancy at 446 and four times `free_gap_five` gives the upper
probability by [the two-link calculation](open_tail.py). Subtract to
get the nonzero-charge probability. For the two lines and equal sums
with phases 1 and i, call the four differences a,b,x,y and put z=(a+b)/2.
The uniform lower bound min(a,b)−|x−z|−|y−z| exceeds .70 N and .78 P
even after subtracting 5·6·.000020 for the earlier probe tolerances.

First appointments from 446 outward are writes 3,9,15,16,17,18,24.
The inward appointment on 446 comes after the first outward one. As in
[the upper comparison](front_gap.md), only a stock originally at 446
can arrive on time, by d forced transfers. For initial charge q the
probability multiplier per link is

    [(π/4) sin ω / ω]² > .497,    ω²=(π/4)²+[(e²−(e+q)²)/216]².

Remove that stock in the calculation and **shift the entering field
from e to e+q**. This preserves every field seen by the followers.
The empty prefix contributes only a common phase, and at each required
transfer the two comparison places are still vacant. The followers evolve
unitarily, even on correlated inputs. Different transmitted labels give
orthogonal outcomes. For the gap, use the [coherent follower bound](front_gap.md#1--bound-coherent-motion-of-the-followers).
Link d−g has had zero repeats in the first row and one in the second,
so the conditional miss rates are at most zero and 1/8. For the last
row j repeats cost at most (4/5)³⁹⁵·8ʲ⁻¹. No intermediate measurements
are made. The long-distance result concerns the first possible arrival
on this preparation. It leaves the later frequency f open.

## 1 · Why only one charged rank needs tracking

Keep the [one-rank scores](escort_bound.md#1--a-conserved-comparison-outside-a-meeting)
separately for the four possible slopes. Before X the cut is e=0 or −3,
regardless of any earlier uppers. Moving X right changes the electric
price in rungs by b=e²−(e+q)², **−1,−9** on N or **5,−27** on P
for charge q=1,−3 respectively. All are nonzero.

For a strip starting at l, put a=l+70. At each clock cut use T, the sum
of the [translated column](triple_packet.md#1--why-all-three-separated-launches-last)
outer products centred at or left of a, divided by H=1+10⁻¹⁸.
Use any proper continuation of the appointments for this calculation.
Act on X with all other positions and labels, the label at X and its
occupied rank fixed, compressing to the allowed positions. This defines
one positive contraction at each cut, irrespective of the upcoming visit.

**Accuracy.** At radius 210, 380-decimal interval arithmetic gives
per-sweep residual below 10⁻²⁷, overlapping phase chord above .003 and
absolute column sum at offsets of magnitude ≥70 below 10⁻¹¹. Magnitudes
are independent of the appointment order. The column Gram row bound
is 1+840·2·10⁻²⁷/.003 < H. The full row Gram has diagonal one and
bandwidth 420, so its difference from H times identity has norm at most
841(H−1) by positivity. Row and column sums thus bound the action of
T on inputs right of a by at least 70 places, and of I−T equally far
left, by δ=1.1·10⁻¹¹ each. Free one-rank transport costs at most
2·423·10⁻²⁷ per visit by the residual bandwidth.

**Localize the comparison.** For one visit take the strip with either
end removed if its contact crosses the boundary. This leaves whole
matching blocks including waits. At both cuts replace T by identity
for X left of this interval, zero for X right of it, and its compression
inside. The two discarded input regions have the stated tail bounds.
Removing their rows and columns costs at most 4δ at each cut. The new
scores and actual turn preserve the three regions and the number of
stocks in the interval. The exterior scores have zero change.

Inside, restrict both input indices of the score change to cases where
X shares no active link with another stock. On these columns the turn
factors as the independent charged turn times the spectator turns.
Indeed the stocks before X are uppers with entering field e, and those
after X see e+q. Extend each list independently across the guide for this
one calculation. On the stated columns their active blocks do not
overlap the first charge or cross it. Summing the squared cuts by
successive charge increments gives the separate position terms and a
common constant. The remaining turns are therefore identical on both
sides of each X interference term and cancel by unitarity. The original
score change on this compression costs just the free transport error.
Clipping it costs another 8δ at most.

The only remaining block has X and another stock in the interval.
For input weight P there and meeting weight J, the change is at most
P by positivity. It also costs at most 2√(P J) plus the nonmeeting
error, by comparing the normalized block with its normalized nonmeeting
projection in trace norm. If J=P use the first bound. Enlarge both
weights to the reported strip rates. Thus per visit the total error is
below 16δ+2·423·10⁻²⁷. The initial score is at most δ. At the terminal
stop T dominates the X≤16 test up to 3δ by the same tail estimate.
Sum over visits and the three strips, then apply Cauchy–Schwarz. The
checks on a small native sector with two uppers include interference
between meetings and nonmeetings, which a linear charge-contact count
alone would miss.

## 2a · A nine-stock control that resolves the difference

Use the first strip alone, dropping the divisor three. Put one positive
at 158 (1557806308), the other eight stocks at 448…455. On the second
arm exchange that positive with an upper in the rear at preparation.
Keep all nine live. At write 840 compare **any occupancy** in 0…16.
The first strip's mark is impossible on both arms. Even moving at every
outward opportunity the second occupied place cannot get below 204.
For a charged pilot the initial score bound still holds since 158−87=71.
Thus the charged arrival rate is at most **.0000002523**.

In fact the terminal question depends only on places 0…264 at launch.
Trace its support backwards through the disjoint contacts with their
local electric registers. The rear cannot affect this report, so the
only possible arrival has the pilot's label. For the upper, all relevant
exchanges have zero detuning. Iterating the exact half-swap with Gaussian
integer numerators and denominator 2 per write gives an arrival rate
above **.40584526**. Absolute errors below .20 per arm separate the two.
This changed placement checks the need for a nonzero charge. It does
not give a breakup energy, survival of three identified groups or a
rest comparison on the original releases.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.charged_watch"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charged_watch"
~~~
