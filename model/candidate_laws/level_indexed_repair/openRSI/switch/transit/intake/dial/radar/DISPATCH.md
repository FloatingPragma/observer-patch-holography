# Can observers separate flight from waiting?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** In 64 settings (48 distinct signed histories), payment 14 from 170 to 131 spends longer in flight than payment 12 under every calibration in the family below. Flight means the interval between the signed issue and its matching receipt. The sender may wait any amount compatible with the records. If the relative clock rates can change with the preparation, even the sign can reverse.

**The list of readers matters.** The ratio band below assumes a common function of just 77, 106, 50 and 71. It leaves out 135 and 100. [Including 135 reverses all 64 comparisons](BOUNDS.md) even with the same local rates. [Using only 135](../returns/peer/drift/pulses/PAYER.md) admits every positive ratio on these orders and gives a different interval prediction at 170.

[A later test](WITHIN.md) removes the need for rates to transfer between trials on twelve fresh purchases. It uses payments 17 and 28.

[Preparation and earlier clocks](README.md) · [Native runs](dispatch_acquire.py) · [Reconstruction and checks](dispatch.py) · [Compared records](compared.json.gz)

## What the observers can check

Start after 18’s credit 57. Call 131’s $i$th receipt from 170 $A_i$, its matching issue by 170 $D_i$, and 170’s $j$th receipt from 135 $B_j$. Use the [same buyers and openings](../returns/peer/MENU.md). A pulse always denotes the receipt itself. The surrounding intake may contain other receipts.

On the 64 settings, 170 sees $B_{15}$ at its credit 52 and $B_{17}$ at 59. It issues payment 12 after $B_{15}$ and payment 14 before $B_{17}$. At 131, payments 12 and 14 arrive at credits 65 and 73 with 170’s marks 52 and 58. Thus

$$
B_{15}\prec D_{12}\prec D_{14}\prec B_{17}.
$$

**A forecast before payment 14.** On the original 2,343 purchases, 170 received from 131 then 215 at credits 57 and 58 precisely on the three openings with extra buyers 14, 29, 31 and 50. We froze those two senders as a test for the dispatch pattern. At the time of the decision payment 12 is already history. What remains to predict is the later issue, the mark at 131 and the next pulse at 170.

| Test on that preparation | Settings | Matching dispatch patterns | Identified by the two senders |
|---|---:|---:|---:|
| Add one unit to any buyer or move one between two of the other eight | 204 | 14 | 14 |
| Move one unit between the four and the other eight in either direction | 192 | 1 | 1 |
| Reverse receiving priority at 131, 135 or 215 separately | 9 | 9 | 9 |
| Reverse priority at 170 | 3 | 3 | 0 |
| Reverse priority at 77 or 106 on the first 17 positives | 34 | 34 | 34 |
| Fund 77 or 106 with one additional unit on the same 17 | 34 | 0 | 0 |

No false positives occurred. Three settings in the first row repeat earlier five-buyer purchases and 96 in the second repeat four-buyer purchases. On the one positive in the second row and all 34 priority changes at 77 or 106, the additional predicted native marks held. At $A_{14}$, 131 saw 106’s credit **76**. At $B_{17}$, 170 saw 77’s **117**. The [independent registrations](watches.json.gz) reproduce identical signed books under both traversals. Each registration supplies its own pair of marks.

## Four more journals and two local clocks

When the observers compare their books, match each receipt to the corresponding issue by ordinal on its directed contact. Follow those issues back through the local histories. Let $X$ list how many signed entries from 77, 106, 50 and 71 have reached the pulse through this ancestry. Count an entry once, including issues. These four lengths are reconstructed after disclosure. The native credit marks above are individually available at reception.

Consider the following family of dates in comparable units.

$$
t(A_i)=a+P(i-1)+f(X_{A_i}),\qquad
t(B_j)=b+Qj+f(X_{B_j}).
$$

The positive increments $P,Q$ price the local pulse counts. A common function $f$ of the four lengths contributes to both dates. Allow arbitrary origins and even a fresh function on each purchase. Require strict causal order. Only the ratio $P/Q$ must transfer for the inference below. No origin or duration comes from the scheduler.

**The exact range over the whole test is $8/7<P/Q<7/6$.** In the [longer trial](trains.json.gz) with seven additional units per buyer on opening B, the following ordered pairs have identical $X$ within each pair.

| Earlier | Later | Shared lengths in the order 77, 106, 50, 71 |
|---|---|---|
| $A_{10}$ | $B_{13}$ | 114, 70, 142, 148 |
| $B_{21}$ | $A_{17}$ | 180, 118, 227, 232 |
| $A_{23}$ | $B_{28}$ | 234, 160, 292, 298 |

Subtract dates. The first two rows require $7P>8Q$ and the last two require $6P<7Q$. The first two comparisons also hold with five extra units per buyer on openings A and C. Thus the lower limit for the flight test only needs transfer within each opening.

For sufficiency the replay gives weakly ordered dates at both endpoints, using the integer pairs $(P,Q)=(8,7),(7,6)$. Set $f=1000\sum X$ and choose $a-b$ as the greatest lower limit from all B pulses preceding an A pulse on that purchase. The replay checks every upper limit. Interpolating either endpoint with the strict example below covers the open interval. All unmarked entries can be inserted in causal order between marked ancestors and descendants. This proves feasibility on the finite records.

## What follows for travel

Each of the 64 cases has $X_{A_{12}}=X_{B_{15}}$ and $X_{A_{14}}=X_{B_{17}}$. Put $F_i=t(A_i)-t(D_i)$. Since the dispatch interval fits strictly inside the B interval,

$$
F_{14}-F_{12} > (t(A_{14})-t(A_{12}))-(t(B_{17})-t(B_{15}))
=2(P-Q)>2Q/7.
$$

Even if each pulse date differs from the formula by at most $\epsilon Q$, the lower bound becomes $(2-36\epsilon)Q/7$. The rate witness can lose $4\epsilon Q$ on its seven increments and the flight comparison another $4\epsilon Q$. The sign survives through $\epsilon=1/18$.

**Control.** Release the transfer of rates. On each of the 64 targets choose $P=198,Q=200,a-b=900$ and $f=1000\sum X$. Every pulse comparison holds. Place $D_{12}$ one unit after $B_{15}$ and $D_{14}$ one unit before $B_{17}$. These placements respect all marked predecessors and successors. The flights now take **77 and 75** units. Other purchases can keep their original dates. A comparison of physical rates across funding changes is essential.

## How the dates were chosen and tested

Write $K=X_1+X_2$, $H=X_3+X_4$. Let $\delta=1$ if 131 at $A_{10}$ has already heard $B_{13}$ and zero otherwise. This bit uses a comparison of the two books. On the 64 cases $A_{10}$ precedes the twelfth dispatch. The table gives $(P,Q,a-b,f)$, with $b=0$ as a convention.

| Frozen formula | Check on other records | Passed strict pulse order |
|---|---|---:|
| $7,6,15,2K$ | Original 2,343 and 24 longer settings | 2,343 and 4 |
| $30,26,67+2\delta,8K$ | 321 five-buyer and [48 longer settings](longer.json.gz) | 321 and 44 |
| $46,40,105+2\delta,12K$ | [72 more settings](final.json.gz) | 50 |
| $46,40,105+2\delta,12K+30H$ | [72 fresh paired grants](paired.json.gz) | 72 |

The three openings with buyers 14, 29, 31 and 50 were used in selection. The last formula also works on all **3,257 distinct settings**, counted by opening, grants and changed priority. Its coefficients and readers were selected on earlier records. The check asks whether the resulting dates respect every observed pulse order, including transitive comparisons. It uses information from the pulses being dated. This differs from forecasting a future reading at credit 58.

**Why add two journals?** With just 77 and 106, six extra units each plus one at 71 on A gives $B_{21}\prec A_{17}$ and $A_{28}\prec B_{33}$ with equal prefix pairs. This requires $11P<12Q$, incompatible with the lower limit above. Under the third formula, the latter comparison and two others on A with eight extra each plus one at 0 fail. These are $B_{19}\prec A_{15}$ and $A_{31}\prec B_{37}$. No single observer other than 131 and 170 changes its signed prefix across all three comparisons. So no common function of the old pair and one more prefix can repair all three at those fixed local prices and offsets. The additional two suffice. This minimality concerns that repair only.

**Replay.** Run `python3 -IBS dispatch.py` here. Add `--rebuild` to reconstruct the projections from signed histories. Run `python3 -IB dispatch_acquire.py` with the reference build tools to repeat the five new acquisition batches. The [first batch](dispatch.json.gz) and the others keep all controls.

This is a conditional result for OW-26 and OW-27. The missing measurement is whether the same relative pulse price and common contribution describe independently timed intervals under the different loads. Attributing the change to gravity also requires a matched source, range and direction test.
