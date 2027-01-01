# One receipt gap spans three at the relay. The next fits inside three.

**2b · Level 202 patch, seed 1486.** Observer 40 cannot convert receipt gaps to observer 23's gaps with one fixed ratio, even on one undisturbed prefix. Three receipts at each observer prove the change. The same comparisons work in 168 histories covering all six intake orders at 23. A later comparison shows exactly when forgetting that order loses a prediction about clocks.

[Signed records](spans.json.gz) · [Native acquisition](spans.py) · [Check the order and the proof](span_check.py) · [Payment comparisons](PAYMENT.md)

## The two observers

Write $F_j$ for receipt $j$ at 40 and $L_i$ for receipt $i$ at 23. Order each observer's own entries and match payments by sender, recipient and ordinal to their receiving entries. Use $<$ only when a directed path proves strict precedence.

The records give

$$
F_2<L_5<L_8<F_3<F_4<L_{11}.
$$

There are three cross-observer comparisons here. From $F_2$ to $F_3$ the gap at 40 **contains** the three gaps at 23 from 5 to 8. From $F_3$ to $F_4$ the next gap **lies inside** the three gaps at 23 from 8 to 11. Both comparisons precede the first intervention at 38. The earlier $F_1<L_2$ also gives the comparison of two gaps with six.

Every common assignment of dates that respects this order has

$$
\frac{F_3-F_2}{(L_8-L_5)/3}>3,\qquad
\frac{F_4-F_3}{(L_{11}-L_8)/3}<3,
$$

where differences denote intervals in that assignment. Thus no choice of origins and constant positive durations per receipt at these two readers can work. The proof requires neither a common start nor any value for a signal delay. It does require strict order for successive entries and for matched transfers. No positive lower bound on the size of the change is asserted by these strict inequalities alone.

**Control on the endpoints.** Keep all receipts starting at one through 10 at L and 4 at F, or through 11 at L and 3 at F. Dates $L_i=8i$ and $F_j=26j-13$ respect every induced strict comparison on either smaller set. The checker tests all cross-reader paths through all eight books. Unassigned entries can be inserted in a linear extension, with arbitrary room between distinct real dates. Thus the two upper endpoints are necessary in that rectangle of prefixes. The example dates have no calibrated units.

## A later comparison that depends on booking order

Use the same eight workers as in [the payment test](PAYMENT.md#preparation-and-clocks), with 21 occupied, 38 empty, and doors `00020001` in order 19, 8, 21, 38, 23, 10, 3, 40. Let 40 start. Use reversed intake priority elsewhere and vary the order of 10, 38 and 40 at 23. Each sponsor gets $3(22+4n)$ grants, the second after the first issues three times. Each makes $22+4n$ full triples.

At 38 give $a$ grants at the end of the intake reaching receipt $7+3n$ and $6-a$ at the intake reaching $8+3n$. Use each integer $a$ from zero through six. The records cover $n=0,2,17,100$ and both traversal orders. This preparation lies outside the 220-class menu. The sponsor doors, funding and grant triggers differ. The total of six is part of the hypothesis.

Consider the two spans

$$
[L_{23+6n},L_{26+6n}],\qquad [F_{8+2n},F_{9+2n}].
$$

At **40**, count issues between receipts $6+2n$ and $7+2n$. Or at **23**, count issues between receipts $17+6n$ and $18+6n$. Either gap selects the row. Use one earlier payer at 23 to decide whether the remaining comparison follows. All these readings are in the causal past of both starts.

| Issues at 40 | Issues at 23 | First part of grant | Always ordered | Extra comparison |
|---:|---:|---|---|---|
| 6 | 2 | 0 or 1 | L starts before F | L ends after F exactly when payer 7 at L was 40 |
| 3 | 0 | 2 through 6 | L ends before F | L starts after F exactly when payer 3 at L was 40 |

Whenever the extra comparison fails, the two indicated endpoints are incomparable. Either order between those endpoints is possible in a linear extension. An absent path gives no equality of dates. With 40 first in 23's priority both tests succeed. For $n\ge2$ the earlier pair of spans obtained by replacing $n$ by $n-2$ in the indices follows the first row on the very same history. In the second row with both tests satisfied, the containment therefore switches within that history.

**What changes at 23?** Payer 7 is 40 exactly when 40 precedes 38 in the installed order. Payer 3 is 40 exactly when 40 precedes 10. For fixed grant split and shift, changing the order preserves the seven other signed books, all issue counts at receipt and the payers as a multiset at each intake at 23. Every intake at 23 contains a payment from 40 and is followed by at least one issue if service continues. Counts therefore distinguish successive intakes. Recording the individual payer order restores the distinction. This is a comparison of booked entries. It assigns no unobserved arrival times to payments within an intake.

## How much must the periods vary?

For each reader $X$ let $K_X$ be the allowed ratio of longest to shortest **receipt gap**. Only these two readers have gap constraints, each with an independently chosen positive unit. Use the [two-clock criterion](../switch/transit/TWO.md) on **one complete recorded history at a time**. For each F span enclosing an L span take the number of enclosed L gaps per enclosing F gap. Let $r_F$ be its maximum. Define $r_L$ by exchanging the readers. The exact condition for dates preserving all strict comparisons is

$$
 K_F K_L > r_F r_L.
$$

The early gap readings and payers above determine the two maxima.

| Issues at 40 between receipts $6+2n$ and $7+2n$ | $r_F$ | $r_L$ |
|---|---|---|
| 6 | 3 | $1/3$ |
| 3 | 4 if payer 7 at L was 40, otherwise $3+1/(2+2n)$ | $2/5$ if payer 3 at L was 40, otherwise $1/3$ |

In particular if 40 has first priority at 23 and the gap contains three issues, the product must exceed **8/5**. At least one of the readers must have a spread greater than $\sqrt{8/5}$. If the product exceeds the stated threshold the criterion constructs a feasible assignment of dates on this finite order. That sufficiency uses the freedom of all other intervals and delays.

### Computing the maxima

Put $t=6+2n$. For each $F_j$, write $3j+p_j$ for the latest L index known to precede it and $3j+q_j$ for the earliest L index known to follow it. Ignore an absent upper restriction. These are visible from the paths. F receives only from L. Its only issue to another worker in the next triple goes to L. Thus the lower index counts L receipts through the issue paying $F_j$, and the upper index is the L receipt of that next payment from F, when present.

The [check](span_check.py) verifies the following offsets and also maximizes both ratios directly. Every $q_j\ge-1$, with $q_4=-1$. Every $p_j\le-1$ except for $p_t=0$ when $a\ge2$. For $i<j$ the largest gap count at L enclosed by $F_i,F_j$ is $3(j-i)+p_j-q_i$ when positive. The fewest L gaps enclosing them is $3(j-i)+q_j-p_i$ when the upper endpoint exists. The early chain already realizes 3 and $1/3$. Only $p_t=0$ can improve either maximum.

* To raise $r_F$, use the last $i<t$ with $q_i=-1$. That index is $t-1$ if payer 7 was 40 and 4 otherwise. This gives $3+1/(t-i)$.
* To raise $r_L$, use the first $j>t$ with $q_j=-1$. That index is $t+2$ if payer 3 was 40 and is absent otherwise. When present it gives $2/(6-1)$.

**If distinct entries may share a date.** Allow equality on paths while still requiring positive gaps for each of the two readers. On the early prefix the chain then permits $L_i=i$, $F_j=3j-1$. With constant gaps it forces this choice up to a common scale and origin. For $a\ge2$, the further measured path $L_{3t}<F_t$ contradicts even the weak date inequality. For $a<2$ the bounds on $p,q$ show these dates respect all weak comparisons between the two receipt lists.

## Why the predictions continue to later positions

In each service a worker issues at most three payments while keeping one resident. Each sponsor can pay its three from its initial funding alone. Each payment to a worker arrives before the next service. Ordering receipts from one service cannot change the holdings or next door. The [finite check](span_check.py) compares this rule to every signed entry.

On an unperturbed continuation, compare the replies to F turns 8 and 12. The six nonsponsor holdings, every next door and the next lane are identical. Receipt counts at 38, 23 and 40 advance from $(4,11,4)$ to $(7,17,6)$. The four extra turns add 3, 6 and 12 **issues** respectively. Inserting this repeat before the intervention increases the trigger at 38 by three. The grant intakes, subsequent issues and comparison endpoints shift by those counts.

Use the tests at $n=0$ for the later spans and $n=2$ for the within-history comparison. The endpoints and gap measurements in those tests come after the boundary at turn 8. A path starting later cannot pass through an earlier entry. The translated segment therefore has the same directed comparisons. The first seven payers at 23 and the early clock obstruction are already fixed before the repetition.

For the offset proof, the first four F receipts and their next payments to L occur through turn 8. Each inserted repeat adds exactly two F receipts after them. Their offset pairs are $(-2,-1)$ and $(-1,0)$ when payer 7 was 40, otherwise $(-2,0)$ and $(-1,0)$. The check reads the inserted block on the $n=2$ record. The upper index for its last receipt uses the next payment to L. That payment is fixed too, since the next service starts with the same doors and holdings and the extra grants are still ahead. The original suffix gains six L indices per two F indices. This preserves the offsets. The last earlier and first later indices used in the maxima therefore follow the displayed formulas by induction. These predictions hold for any nonnegative integer shift with adequate funding and book capacity. The comparison to $n-2$ requires $n\ge2$.

## Calibration and replay

For [PC-1069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) this tests a finite assumption about changing clocks. A constant conversion of raw receipt periods fails on the specified history. The records give neither a unique duration nor the quantum evolution of the gravitational constraints. For [OW-27](../../openwave/README.md) the same source still needs a proper time or signal calibration and a bearing measurement. No gravitational cause of the change is established.

From this folder run `python3 -IBS span_check.py` for the archived comparison. With the native model environment run `python3 -IB spans.py` to reacquire the records in both traversals.
