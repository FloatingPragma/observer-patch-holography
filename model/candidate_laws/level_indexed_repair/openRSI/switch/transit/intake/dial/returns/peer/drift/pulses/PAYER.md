# One payer can replace four journals

**2b · bounded Level 202, q97, seed 1477.** Observer 170 has a way to distinguish two formulas that both fit all 3,275 settings. On twelve purchases, time the two intervals between its 13th, 21st and 33rd receipts from 135. The new formula predicts a ratio of **1.500**. The [earlier four-reader formula](../../../../radar/DISPATCH.md#how-the-dates-were-chosen-and-tested) predicts **about 1.295**. These predictions require a timer independent of the payment counts. They concern the same records.

[Replay](payer.py) · [Reached lengths at 135](payer.json.gz) · [Flight bound with four readers](ISSUE.md) · [Tests of candidate timers](STOPS.md)

[Twelve subsequent trials](DELIVERED.md) test the formula unchanged and show how 170 computes its dates from marks on arrival.

## The choice of outside observer

After 18's receipt 57 let $A_i$ be 131's $i$th receipt from 170, and $B_j$ be 170's $j$th receipt from 135. Match each issue and receipt by direction and ordinal. At either pulse let $N$ count the signed entries of 135 reached by following those links and local order backwards. The count includes issues. It is reconstructed after disclosure.

For both trains use one price per signed entry at 135 and one offset between origins. The following dates respect every strict pulse order with **the same numbers on all purchases**.

$$
 t(A_i)=117+46(i-1)+20N(A_i),\qquad
 t(B_j)=40j+20N(B_j).
$$

The local increments $P=46,Q=40$ are the same as in the four-reader comparison. The offset is a convention for assigning dates after the supplied cut. No synchronization at that cut was measured. Settings count openings, purchases and priority changes. Some have identical books. The reader and its price were selected after seeing these records.

## Is another single journal possible?

Fix $P/Q>9/8$. Allow the two trains to share an arbitrary function of one outside observer's reached prefix, with fresh origins and a fresh function on every purchase. At a matched pair of prefixes this contribution cancels. Write a pair as A index followed by B index.

* On opening A with seven extra units per buyer and an additional unit at 44 and 71, $B_{21}\prec A_{17}$ with every outside prefix matched. Also $A_{20}\prec B_{24}$. Only 71, 100 and 135 change at the second pair. Any other single choice would require $3P<3Q$. The same argument excludes using no outside journal.
* On A with six extra units each plus one at 29 and 31, the prefixes at 100 match within both $(17,21)$ and $(25,30)$. On B with six each plus one at 46 and 71 this holds at 71. The orders $B_{21}\prec A_{17}$ and $A_{25}\prec B_{30}$ require $8P<9Q$ in either case.

Thus **135 is the only possible single outside reader** in this rate range. This uniqueness is about the number and identity of outside books in the proposed formula. The two local pulse counts and the choice of what to count remain inputs.

## What the order fixes

Let $a$ be the offset, $C$ the price per entry at 135 and $P,Q$ positive. For each A pulse keep the latest B preceding it, if present, and the earliest B following it, if present. In the next two inequalities $i$ starts at one.

$$
 B_j\prec A_i:\quad a>jQ-(i-1)P-C[N(A_i)-N(B_j)],
$$
$$
 A_i\prec B_j:\quad a<jQ-(i-1)P+C[N(B_j)-N(A_i)].
$$

Along each pulse train all lengths are nondecreasing. Each lower limit is nonincreasing with $C$. Every upper limit grows strictly because the length at 135 increases by at least two in the second comparison. This is a checked property of these books. It follows that **any positive ratio $P/Q$** is possible with a large enough common price and one offset. All other entries can be inserted in causal order between dated ancestors and descendants.

At $P=46,Q=40$, the replay compares every lower and upper limit in exact arithmetic.

| Offset allowed | Exact condition on $C$ | Binding comparisons |
|---|---|---|
| Fresh for each purchase | $C>16$ | A with ten extra each, $B_{13}\prec A_{10}$ and $A_{38}\prec B_{44}$ |
| Same for every purchase | $C>58/3$ | Replace the first comparison by $B_{19}\prec A_{15}$ on A with eight extra each and one extra at 0 |

In the first row $106<a<58+3C$. In the second the lower limit becomes 116. At $C=20$ the common interval is exactly $116<a<118$. The replay uses half these units.

## How a flight prediction changes

Take the [18 B purchases](../../../../radar/WITHIN.md) with seven extra units per buyer plus an extra pair under the usual priorities. For the twelve without 46 the three lengths $N$ at 131 are 71, 124 and 192 at $A_{10},A_{17},A_{28}$. At 170 they are 76, 124 and 196 at $B_{13},B_{21},B_{33}$.

| Timing proposal at 170 | First interval | Second interval | Second divided by first |
|---|---:|---:|---:|
| Only 135, at the displayed prices | 1,280 | 1,920 | 1.500 |
| Earlier formula with 77, 106, 50 and 71 | 6,758 | 8,754 | 1.2954 approximately |

In the first row the ratio stays $3/2$ for **all** positive local increments and nonnegative prices because the two intervals have 8 and 12 pulses and gain 48 and 72 signed entries. The second prediction is specific to the earlier fixed coefficients. An absolute ratio error under 0.10 keeps the two predictions disjoint. The comparison needs no conversion between observers.

Let $D_i$ be the issue at 170 matched to $A_i$. The four-reader family [forces flight 28 to exceed flight 17](../../../../radar/WITHIN.md#one-assumption-removed) on these twelve. With 135 alone the displayed dates instead give $t(A_{17})-t(B_{21})=13$ and $t(A_{28})-t(B_{33})=-41$. On **all eighteen** purchases the replay holds every pulse date fixed, puts $D_{17}$ one unit before $A_{17}$, and puts $D_{28}$ half, one or one and a half units before $A_{28}$. All choices respect the full [dispatch windows](ISSUE.md#controls-at-fixed-pulse-dates). The later flight can be shorter, equal or longer.

## Can 170 build either timer from the payment counters?

On these twelve trials, give each direction and partner its own nonnegative weight, and optionally price the longest payment path in each interval. The weights may change from one trial to the next. Use only 170's book for signed counts. The path calculation additionally uses the disclosed books.

| Interval | Issues to 131, 135, 215 | Receipts from 131, 135, 215 | Longest path |
|---|---|---|---:|
| $B_{13}$ to $B_{21}$ | 6, 7, 7 | 8, 8, 4 | 40 |
| $B_{21}$ to $B_{33}$ | 12, 11, 11 | 12, 12, 9 | 78 |

Each second count is at least $3/2$ times its first. This already excludes the earlier fixed formula. Equality is possible only by counting receipts from 131 and 135. Now include **one more stop at $B_{17}$**. Each half of the first interval contains four receipts from each of those senders. Such a timer must give equal durations. But the prefix at 135 grows by 26 entries in the first half and 22 in the second. The one-reader formula assigns $4Q+26C$ and $4Q+22C$. Equality is impossible at any positive price. Thus even 170 alone can exclude these counters as a realization of either proposed timer.

The [four-stop exclusion](STOPS.md) still applies with 135 included. It matched every other observer. These alternatives explain why fitting causal order by itself cannot establish a flight duration, even with common rates, prices and offsets. The formula supplies no field source or gravitational interpretation.

Run `python3 -IBS payer.py` here to check the pinned projections, the three exclusion purchases and the 18 controls. Add `--rebuild` to reconstruct all lengths at 135 from signed books.
