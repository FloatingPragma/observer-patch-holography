# Two bits predict when the other observer hears back

**2a and 2b · OW-27 and OW-26 · bounded Level 202 opening 1486.** Observer 23 can predict the first arrival of a mark at 19 **and** the mark arriving at 40. The shorter balanced purchase matched all **1,448 pairs**. Both ends repeated prefixes of their longer histories. The unequal control broke the forecast. Even knowing its entire local payment book and carried marks, 40 cannot make the same forecast alone.

With strictly increasing dates and exactly constant delays for fresh marks in each direction, **40 needs four possible reports and 19 needs none** to date the balanced exchange. Allow any positive tolerance in either delay and both can dispense with a report. Physical durations and whether these transfers can model light remain open.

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

We found the pattern at 3,120 units per side. We then [fixed the rule](TWO_PLAN.md) and ran 1,820 per side. Each end received 546 payments. The test covers 181 pairs through $j=544$ in each placement and priority. The two traversals were compared before saving each run. Both priorities give the same endpoint records, four distinct books with marks at 19 and one at 40.

Both the signed entries and the raw marks at each endpoint are exact prefixes of the longer records in all eight comparisons. A donor spends three per visit while it has that much. Up to the first smaller payment the two purchases must agree, since the extra balance changes no issue. **1,444 pairs** were already complete before this cut. The four remaining checks are $j=544$ at the two placements (3, 38) and (21, 10) under both priorities. The [later recurrence](WARNING.md) covers all pairs.

The two bits exist at 23. The payments establish their causal priority. The native [mark protocol](../../../SPEC.md) does not deliver the two answers to 40. Observers can use them when reconciling books.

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

Therefore the **longest** gaps at 40, comparing j to j+3, are exactly the positions of the zeros. Every pattern contains a zero. The four sets differ even within the first four such gaps. No change of gain, origin, U or V changes that test. But 40 has exactly the same signed book and raw marks across all four placements at a given budget and priority. Any exact choice of local dates from this data plus a report must distinguish at least four messages, even retrospectively. This worst case assumes no other information at 40, strict local order and exact equality of delays within each direction. At 19 the bit $d_j$ is already known at receipt $j+1$. It is zero when the mark there is $j$, one otherwise. Thus 19 can reconstruct each block below from its own marks, starting with $d_1=0$.

**Sufficiency.** Choose any real $D>3$ and take $U=\lfloor D/2\rfloor$, $V=D-U$. Put $a_1=b_1=0$ as local origins. Starting at $j=1$ with $d_1=0$, and then every three receipts, use

$$
 b_{j+1}=b_j+1,\quad b_{j+2}=b_j+2,\quad b_{j+3}=b_j+D-d_j,
 \qquad a_{j+1+s}=b_{j+3}-U+s\quad(s=0,1,2).
$$

Stop at the last actual receipt, using the formula for the final dates even if the next turn falls beyond the book. Each block advances by more than two, leaving room for its two intermediate receipts. Substitution gives both delays for every fresh mark. Earlier carried marks remain strictly in the past by monotonicity. The replay checks every crossing for $D=7/2,4,5,8$. The assignments disagree even with $b_3-b_2=1$ held fixed. This is a family of possible comparisons, with no independent measurement of a round trip in those units.

**Positive tolerance.** Keep the two intermediate dates at 40 but always advance by four. Choose $0<s<1$ below the tolerance. Set $a_{j+1}=b_j+2$ and date the next two receipts $s$ and 1 later. Then $U=2$ and the delays back are $2+s d_j$. If only U may vary, subtract $s d_j$ from all three dates at 19. Then $V=2$ and the delays out are $2+s d_j$. Both constructions preserve strict order with no report. The replay checks both at $s=1/1000$. This uses the freedom to make one gap arbitrarily small.

## Why one successful clock test was insufficient

The [earlier route fit](ROUTE.md) dates 19 by three units per receipt plus one per newly learned opposite tick. Use the reversed weights at 40. This multiplies both earlier readings by three. At 3,120 per payer the [registered test](BOTH_PLAN.md) gave the following per priority. Only fresh marks on both legs count. The table counts all such trips. A fresh mark can travel through any available relay.

| Payers | First price at 19 | Later at 19 | At 40 including first |
|---|---:|---|---|
| 3, 10 | 12 | 310 at 15 | 156 at 12 |
| 3, 38 | 15 | 310 at 15 | 156 at 12 |
| 21, 10 | 15 | 77 at 12, 155 at 15, 78 at 18 | 155 at 12 |
| 21, 38 | 12 | 310 at 12 | 311 at 12 |

All 300 registered launches at 19 per placement were complete. On 21 and 10 their split was 75, 150, 75. At 40 every qualifying trip costs 12. Its book and marks are identical across placements. The selection of trips requires 19's book too. A launch at 40[j] reaching 19 at $j+1$ returns exactly at receipt $j+3$ of 40 if within the book. A late arrival at $j+2$ has no exact second leg, as 40 skips that mark.

**One trial already rules out this calibration with constant delays.** At 3 and 10, launches 19[5] and 19[11] are 24 units apart, as are their arrivals 40[7] and 40[13]. Constant outward delay fixes the unit conversion at one. Yet 19[5] → 40[7] → 19[9] costs 15 and 40[4] → 19[5] → 40[7] costs 12. Both would have to cost $U+V$. Different paths or waits can still explain the difference.

Run `python3 -IBS both.py` here. In the repository environment run `python -B acquire_fronts.py --both` and `python -B acquire_fronts.py --two` to compare the native runs to the archives. The test supplies no freely travelling ray, bearing, mass, range or free fall.
