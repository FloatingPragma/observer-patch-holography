# When can event counts give elapsed time?

**Level-indexed repair v0.1.** On the [R1 settlements](README.md#replay)
Ada and Bea can each fit a clock to four nearby readings. A common
fit fails when the two books put incompatible demands on the same
events. This comparison concerns the proposed count clock. The
final OPH repair law is open.

## 2b · Can a count of events measure the gap between two credits?

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
derives a fourth root of a count ratio for a regular population
approximating timelike diamonds. Test a particular choice of population
on the finite R1 books. This tests a proposed application of the theorem.
It leaves the limit theorem intact.

Use the pooled order of the [executable paper](../../../../paper/executable_observer_construction.tex).
Keep debit and credit distinct. From one tip to the next, count every
entry strictly after the first and strictly before the second along
the arrows. This open interval is the diamond. The [reader](diamonds.py)
uses all working journals. A lone register need not hold that history.

Take nine credits of a register, from its first through its last.
With L credits the selected zero-based ranks are the floors of
$j(L-1)/8$ for j from 0 to 8. Let N count the whole diamond and
$n_i$ count each of the eight parts. A clock measuring elapsed time
along this history must add. Even if it measures the greatest duration
between two tips, the whole must accommodate concatenation through the
intermediate tips. No equality of the eight durations is assumed.

With a common positive scale the exact test therefore requires

$$
T=N^{1/4} \geq S=\sum_i n_i^{1/4}.
$$

If the true durations may differ from the estimates by a fraction e of
each estimate, then $(1+e)T\geq(1-e)S$. The required error allowance
is at least $(S-T)/(S+T)$. The table rounds the lower bounds down.

| R1 reader | Whole count | Required allowance | Required weight ratio | Windows |
| --- | --- | --- | --- | --- |
| Level 0 Ada, 0 | 5,622 | 58.2% | 354 | 2,162 |
| Level 0 Bea, 11 | 5,716 | 59.1% | 433 | 2,025 |
| Level 1 Ada, 0 | 150,903 | 63.7% | 2,237 | 82,082 |
| Level 1 Bea, 7 | 151,376 | 63.7% | 2,301 | 83,232 |

Both Level 0 placements give the same numbers. For Level 1 Ada the
part counts are 16,631, 15,913, 15,024, 13,978, 13,076, 14,501,
16,366 and 17,429. The intervals are disjoint but need not cover the
whole. Giving the whole every entry of the settlement and each part
only its own register's intervening entries gives a weaker bound.
Even this requires at least 24.9% at every Level 0 register and 5%
at every Level 1 register. This bound needs only the local chain
and the total size, even if the remaining order changes.

**Can unequal positive event weights rescue the exact conversion?**
Use one weight per entry across all intervals. Scale the smallest
weight to one and call the largest K. After raising the concatenation
inequality to the fourth power, subtract the sum of part weights.
Only the entries of the whole outside the parts remain on the left.
The right contains only mixed terms with positive coefficients, so
replacing all weights there by one gives a lower bound. Thus

$$
K\left(N-\sum_i n_i\right) \geq S^4-\sum_i n_i.
$$

The ratio column is necessary with zero duration error. It makes
no claim that an assignment exists. Removing entries changes the test.

**Is the failure confined to long intervals?** For each reader the
last column counts all start credits and strides m with room for
two successive spans of m credits, for every $m\geq3$. Every split
violates the exact inequality, counting all events or counting only
credits in the same causal order. Some shorter spans escape this
test. The windows overlap and supply no independent trials.

To reproduce the scan, label each entry by its latest ancestral and
earliest descendant credit at the reader, including itself. The first
rank must be at least the lower tip's rank and the second at most
the upper tip's rank. Summing this table and removing the two tips
counts each open interval once. Integer square roots taken twice
bound each fourth root within a millionth. The calculation supplies
no absolute unit and makes no exclusion for a continuum limit or
a clock calibrated independently of the count.

### Would selecting a better subset fix the clock?

For one chain of tips there is an exact test. Allow a fixed nonnegative
weight per event, including zero to omit events. Keep the order and
the tips. For each event between the outer tips, find its last strictly
earlier tip p and first strictly later tip q. Call this its bracket.
An event belongs to interval $(i,j)$ exactly when $i\leq p<q\leq j$.
An intermediate tip itself has the two adjacent tips as its bracket.

Let $V(i,j)$ be the sum of weights inside the interval, zero for
$i\geq j$. Subtraction gives the total weight of bracket $(i,j)$.

$$
B(i,j)=V(i,j)-V(i+1,j)-V(i,j-1)+V(i+1,j-1).
$$

**An exact additive fourth-root clock on every pair of tips exists
with free event weights if and only if every bracket is occupied.**

Choose any strictly increasing readings t and absorb the common unit
into the weights. Set $V(i,j)=(t_j-t_i)^4$ for $i<j$. Adjacent
brackets require positive weight. For any longer span let x and z be
the first and last increments and y the intervening duration, possibly
zero. Then the required bracket weight is

$$
(x+y+z)^4-(x+y)^4-(y+z)^4+y^4 > 0.
$$

Only terms containing both x and z survive expansion. An empty bracket
therefore rules out every choice of readings. Conversely, split each
required weight equally among the events in its bracket. Summing over
the brackets inside any interval telescopes to the required value.
Thus on one chain with full support any readings fit. The construction
uses the target readings and has no predictive force. Independent
weights or additional clocks sharing the weights give further tests.

| R1 | Four credit numbers | Whole | First three | Last three | Middle pair | Outer bracket |
| --- | --- | --- | --- | --- | --- | --- |
| Level 0 Ada | 1, 33, 65, 98 | 5,622 | 3,462 | 3,595 | 1,435 | 0 |
| Level 0 Bea | 1, 32, 63, 95 | 5,716 | 3,615 | 3,695 | 1,594 | 0 |
| Level 1 Ada | 1, 193, 385, 578 | 150,903 | 98,707 | 95,410 | 43,214 | 0 |
| Level 1 Bea | 1, 194, 388, 582 | 151,376 | 99,375 | 95,787 | 43,786 | 0 |

At credits 1, 4, 7 and 10 all six brackets are occupied for each
reader. The tests reconstruct the six interval sums for dates
$(0,1,2,3)$ and $(0,1,3,7)$ with exact rational weights. At the wide
spacing even removing entries cannot fill an empty bracket. This
exclusion concerns **additive** time along the chosen chain. It does
not require the same weights across the two readers. Applying the
test to a different order or to new composite events requires fresh
counts.

## 2b · Can Ada and Bea keep one set of event weights?

Individual fits can disagree even where both readers have full
support. Match four consecutive payments from Bea, register 7, to
Ada, register 0, on the ordinary Level 1 settlement. Use the issue
events as Bea's tips A and the receipts as Ada's tips B. Read the
cumulative credit counts at these events.

| Payment ordinals | Bea at issue | Ada at receipt |
| --- | --- | --- |
| 1 through 4 | 3, 6, 9, 12 | 1, 4, 7, 10 |
| 117 through 120 | 351, 354, 357, 360 | 349, 352, 355, 357 |

Assume on these comparisons that one credit per reader has a constant
positive duration. Allow each reader its own conversion factor.
Each tip chain has all six brackets in both examples. Require one
weight per event for both readers within a window. Even the weights
may change between windows. The [comparison](test_shared.py)
propagates four bits through the causal order each way and checks
membership event by event.

For the first window equal credit durations are forced. The two
outer brackets hold the same 43 entries. Both readers require weight
$9^4-2\cdot6^4+3^4=4050$ there in their own units. Equal durations
also suffice. The test gives an exact positive assignment on the
union of both intervals, checking all twelve bracket totals.

In the second window normalize Bea's factor to one and call the
fourth power of Ada's relative factor r. Write $A_{ij}$ and $B_{ij}$
for the **sets** inside the corresponding open intervals, numbering
tips from one. The books give two inclusions.

$$
A_{24}\setminus A_{23}\subseteq B_{24},
\qquad
B_{13}\setminus B_{23}\subseteq A_{13}.
$$

With common nonnegative weights these require

$$
6^4-3^4\leq 5^4r,\qquad (6^4-3^4)r\leq 6^4.
$$

The first requires $r\geq243/125$ and the second $r\leq16/15$.
Each book admits a separate fit. The conflicting bounds exclude
a joint fit even with freely chosen common weights. The windows
are retrospective witnesses. The early fitted equality supplies no
physical calibration and the later failure tests this credit rule
only.
