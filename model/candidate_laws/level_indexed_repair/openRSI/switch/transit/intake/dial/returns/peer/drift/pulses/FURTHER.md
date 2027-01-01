# Two clocks lose a common offset

**2a and 2b · bounded Level 202, seed 1477, q97.** On separate purchases 131 and 170 can date their pulses in causal order with one offset. Keep the same books open and give one unit to buyer 50 at each clearance. By the 79th grant two agreed orders require the offset to be **above 196 and below 188**. All the marks at 170 are still correct.

[Purchase records](../../../../radar/further.json.gz) · [Unit grants](units.json.gz) · [Replay](further.py) · [Which rates can continue?](RATES.md)

[The interval test at 131](SPLIT.md) allows the local rates to vary and compares two rules for charging the same entries.

## What the observers compare

Start at the settled B cut at 18's credit 57 before the collar, with ordinary priorities. Let $A_i$ be the $i$th receipt at 131 from 170, and $B_j$ the $j$th at 170 from 135 after this cut. Order follows local signed entries and each issue before its matched receipt, paired by directed ordinal. Let $N(E)$ count entries on 135's post-cut book in the past of $E$, including issues. Test the [one-journal formula](PAYER.md)

$$
 t(A_i)=a+46(i-1)+C N(A_i),\qquad t(B_j)=40j+C N(B_j).
$$

A further clock would have to establish duration. A grant is an intervention. Its ordinal identifies the trial length.

### Why a mark suffices at 170

In ordinary unmounted service all issues of a half-visit precede delivery. A working destination has only one door from the sender. At receipt of its payment, the latest signed entry of that sender in the receipt's past is exactly the corresponding issue. A later issue in the same visit goes elsewhere and cannot be forwarded until a later half-visit. Later visits cannot reach backwards. This uses the [service order](../../../../../../../../../service.c) and [reciprocity](../../../../../../../../../opening.py).

On this opening 135 starts with 21 receipts. Its $j$th payment to 170 is its $(3j-1)$st post-cut issue by cyclic service. Thus the delivered lifetime credit $m_j$ gives $N(B_j)=m_j-21+3j-1$ for every such continuation. At another cut the initial credit and door phase must be supplied anew. This proves the [previous arrival identity](DELIVERED.md) beyond the sample.

If $B_j\prec A_i$, then $N(A_i)\ge N(B_j)$. If $A_i\prec B_j$, then $N(A_i)<N(B_j)$. Indeed the particular issue to 170 could only reach $A_i$ via $B_j$ or a later entry at 135. Both are impossible. Thus all lower limits on $a$ are nonincreasing in $C$ and all upper limits increase strictly. **Any finite collection of these purchases admits any two positive local rates** if the common price and offset may be large enough. In a finite order the other entries can be inserted between their dated ancestors and descendants.

## Further purchases with two units at 135

Move one unit from 46 to 14 on the standard collar. Add seven at each of the twelve buyers, one more at a single buyer and two at 135. Repeat for every buyer, registering 170 with 131 and separately with 135 under both traversals. The same signed records result. Both forecasts made before this test hold. The delivered mark gives the exact prefix on **457 of 457** arrivals. The proposed $(a,C)=(123,22)$ fails on **all twelve** orders.

At 50 and 71, $B_{17}\prec A_{13}$ with equal prefixes forces $a>128$. The other ten have lower limit 126 at this price. On the older A purchase with six extra each and one at 71, $A_{28}\prec B_{33}$ with two more entries at 135 forces $a<78+2C$. Over the [3,275 settings](PAYER.md), the [twelve concentrated purchases](DELIVERED.md) and these twelve, all inequalities together give the sharp condition **$C>25$**. At $C=26$ the common interval is exactly $128<a<130$. Use 129 below.

A stricter test dates every entry $n$ at 135 as $26n+40j-d$ for its $j$th dispatch to 170 and $26n+40j+K$ elsewhere, where $j$ counts these dispatches through $n$. Propagate the latest dated predecessor separately for entries with and without $K$. On these twelve purchases the exact common interval is $9<K<51$ for either $d=1$ or $2$. Buyers 31 and 50 both exclude $K=56$. Changing $d$ leaves all receipt dates fixed.

## What fails on continuing books

Return to the same settlement before the collar. Give 44 alone one unit, wait for settlement, then repeat without clearing any journal or resetting a hand. Do this for 256 units. Repeat separately from the same opening with 50 alone. The forecasts were that at least one order would fail at $(129,26)$ and every delivered mark would remain exact. The 137 marks all work. With no grant at 135 its entries alternate receipt and issue here, giving $N(B_j)=6j-2$.

| Buyer | Pulses A, B | First failure of 129 at price 26 | First failure of every offset at 26 | Required price through 256 with a fresh offset |
|---|---:|---|---|---|
| 44 | 63, 60 | Grant 82, $A_{16}\prec B_{16}$ requires $a<106$ | Grant 102, $B_{12}\prec A_{12}$ requires $a>-26$ and $A_{21}\prec B_{21}$ requires $a<-28$ | $C>211$ |
| 50 | 59, 77 | Grant 34, $B_9\prec A_6$ requires $a>130$ | Grant 79, $B_{21}\prec A_{15}$ requires $a>196$ and $A_5\prec B_8$ requires $a<188$ | $C>138$ |

These limits also apply when replacing $CN$ by any common function on reached prefixes of 135 that can increase by at most $C$ per added entry. On every ordered pair the linear choice gives the greatest possible increase. The [rate theorem](RATES.md) treats even all books together.

Run `python3 -IBS further.py` here for the records and sharp limits. With the reference build tools run `python3 -IB further.py --acquire` to regenerate both traversals. The grant endpoints locate the first failing prefix. Every contradiction uses only signed orders and the tested timing hypothesis.
