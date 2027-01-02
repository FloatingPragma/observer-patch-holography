# Two bits predict when the other observer hears back

**2a and 2b · OW-27 and OW-26 · bounded Level 202 opening 1486.** Observer 23 can predict the first arrival of a mark at 19 **and** the mark arriving at 40. The rule got all **1,448 pairs** right in a new balanced purchase. The unequal control broke it. Even knowing its entire local payment book and carried marks, 40 cannot make the same forecast alone.

This also solves a limited timing problem. If each direction has a constant delay for fresh marks, a two-bit report suffices to construct consistent dates. Four distinct answers are necessary. The records leave open the delay in local time units and whether these transmissions can model light.

[Longer test plan](BOTH_PLAN.md) · [Books](both.json.gz) · [Shorter test plan](TWO_PLAN.md) · [Books and control](two.json.gz) · [Native service](acquire_fronts.py) · [Replay](both.py)

## A forecast at 23

Use command 1, both payer priorities and both worker traversals after [the same clearance](FRONTS.md). Count receipts locally from one. Keep the raw carried marks, subtracting the sender's opening count when naming a receipt. A fresh arrival means the first receipt carrying that **exact** mark. A jump over a mark does not count.

On each side give one payer the same number of units in one joint purchase. At 23 ask who paid first and whether the eighth signed entry was a receipt. The latter entry precedes receipt 2 at 40 and receipt 5 at 19 by matched payments. No entry of the laboratory schedule enters the forecast.

| First payer at 23 | Entry eight | Repeat these bits | Funded pair recovered |
|---|---|---|---|
| 10 | Issue | 0101 | 3 and 10 |
| 38 | Receipt | 1010 | 3 and 38 |
| 10 | Receipt | 1100 | 21 and 10 |
| 38 | Issue | 0000 | 21 and 38 |

For $j=4,7,10,\ldots$ let $d_j$ be successive bits. Predict that 40 first learns mark $j-2$ of 19 at its own receipt j. Predict that 19 first learns mark j of 40 at its receipt $j+1+d_j$. For example, at $j=7$ the first line predicts 19[9] and the second predicts 19[8]. The first mark of 40 reaches 19[2] in all cases.

We found the pattern at 3,120 units per side. We then [fixed the rule](TWO_PLAN.md) and ran 1,820 per side. Each end received 546 payments. The test covers 181 pairs through $j=544$ in each placement and priority. These are deterministic checks, with two traversals compared before saving each run. The two bits exist at 23. The payments establish their causal priority. The native [mark protocol](../../../SPEC.md) does not deliver the two answers to 40. Observers can use them when reconciling books.

## The control and its first warning

Keep 1,820 at 3 but give 10 only 780. The first two answers stay the same. Both predictions hold through $j=235$. At **238** observer 40 reads 239 instead of 236, and 19 learns 238 at 244 instead of 239.

* At 40 the first difference from the balanced book and marks comes at receipt **236**, which carries 236 instead of 233. At 19 the first difference comes at **239**, still carrying 235 instead of 238. So 40 could detect trouble earlier in its own sequence, but its warning at 236 is outside the signed payment past of 19[239].
* At 23 the first differing signed entry is 1,402 or 1,401 under reversed priority. Following the first onward payments via 10, 3 and 8 reaches 19 at receipt 236 on the unequal purchase, in time for a possible warning.
* A comparison back at 23 even reverses order. Follow 40[236] through its next payment to 23. Follow 19[239] via 8, 3 and 10 to 23. At equal amounts the respective arrival ordinals on 23's own clock are 714 (713 reversed) and 720. At unequal amounts they are **713 and 709**. This identifies the paths on reconciliation. It does not assume the payments announced the discrepancy.

## Why 40 needs four answers

Consider the balanced menu only. For one exposure write $a_i,b_j$ for the dates of 19[i], 40[j] translated to one station's units. Each station may use any strictly increasing dates. Allow any positive affine conversion between stations per trial. Suppose each fresh transfer has stationary total delay U from 19 to 40 and V on the way back. These include handling. Put $D=U+V$. The actual matches require

$$
 b_{j+3}=a_{j+1}+U,\qquad a_{j+1+d_j}=b_j+V,\qquad
 b_{j+3}-b_j=D-(a_{j+1+d_j}-a_{j+1}).
$$

Therefore the **longest** gaps at 40, comparing j to j+3, are exactly the positions of the zeros. Every pattern contains a zero. The four sets differ even within the first four such gaps. No change of gain, origin, U or V changes that test. But 40 has exactly the same signed book and raw marks across all four placements at a given budget and priority. Any exact choice of local dates from this data plus a report must distinguish at least four messages, even retrospectively. This is a worst-case requirement for this comparison with no other side information.

**Sufficiency.** Choose any $D\ge4$ and take $U=\lfloor D/2\rfloor$, $V=D-U$. Put $a_1=b_1=0$ as local origins. Starting at $j=1$ with $d_1=0$, and then every three receipts, use

$$
 b_{j+1}=b_j+1,\quad b_{j+2}=b_j+2,\quad b_{j+3}=b_j+D-d_j,
 \qquad a_{j+1+s}=b_{j+3}-U+s\quad(s=0,1,2).
$$

Stop at the last actual receipt, using the formula for the final dates even if the next turn falls beyond the book. Every block advances by at least three. Substitution gives both delays for every fresh mark. Earlier carried marks remain strictly in the past by monotonicity. The replay checks every crossing for D equal to 4, 5 and 8. The assignments disagree even with $b_3-b_2=1$ held fixed. This is a family of possible comparisons, with no independent measurement of a round trip in those units.

## Why one successful clock test was insufficient

The [earlier route fit](ROUTE.md) dates 19 by three units per receipt plus one per newly learned opposite tick. Use the reversed weights at 40. This multiplies both earlier readings by three. At 3,120 per payer the [registered test](BOTH_PLAN.md) gave the following per priority. Only fresh marks on both legs count. The table includes every such trip after the first. A fresh mark can travel through any available relay.

| Payers | First price at 19 | Later at 19 | At 40 including first |
|---|---:|---|---|
| 3, 10 | 12 | 310 at 15 | 156 at 12 |
| 3, 38 | 15 | 310 at 15 | 156 at 12 |
| 21, 10 | 15 | 77 at 12, 155 at 15, 78 at 18 | 155 at 12 |
| 21, 38 | 12 | 310 at 12 | 311 at 12 |

All 300 registered launches per placement were complete. On 21 and 10 their split was 75, 150, 75. Compare 3 and 10 with 21 and 38. The apparent trip price at 19 falls from 15 to 12. At 40 it stays 12. The spacing of 19[5] and 19[11] and of their arrivals 40[7] and 40[13] is 24 on both readings in both trials. Repeatable outward delay would therefore require the same conversion, while a common two-leg delay would require a change. This calibration fails that interpretation. Buying a different path or waiting a different time can still explain the change.

Run `python3 -IBS both.py` here. In the repository environment run `python -B acquire_fronts.py --both` and `python -B acquire_fronts.py --two` to compare the native runs to the archives. The test supplies no freely travelling ray, bearing, mass, range or free fall.
