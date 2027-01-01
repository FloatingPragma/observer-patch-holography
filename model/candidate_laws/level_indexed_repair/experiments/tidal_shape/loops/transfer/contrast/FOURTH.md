# A fourth reading at observer 110

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 q97.** The [three-return test](../../../../../openRSI/switch/transit/intake/three/README.md) rules out a clock that adds reported credits with fixed nonnegative prices if the delays repeat on each directed contact. Can a busy reader remove the discrepancy? **On one of five purchases, yes. One more reading on that same book recovers the exclusion.** The books give the payments and receipt numbers. The duration statements assume the [width-dependent delays](HANDLING.md), separately on each purchase.

## The reading to add

Use the [five openings and grants](../../../../../openRSI/switch/transit/intake/CLOCK.md). The base purchases A and B have 84 units each. The three extensions of A add one at 0, 5 or 14. These differ from the [two redesigned purchases](README.md). Between lifetime credits 26 and 27, observer 110 pays 83 and receives from 147. Call this interval $F$. Keep the earlier $X,D,Z$ and write $R$ for the round from 0 to 5 and back at single intake prices. Write $h=a_{79}(2)+b_{79}(2)$ for the total handling adjustment at 79 for two receipts.

| At 110 | Lifetime credits | Duration forced by the paths | New credits reported by 110, 79, 108 |
|---|---|---|---|
| $X$ | 15 to 16 | $3R$ | 1, 3, 3 |
| $D$ | 21 to 22 | $R+h$ | 1, 3, 0 |
| $F$ | 26 to 27 | $R-h$ on the extension at 14 | 1, 0, 0 |
| $Z$ | 30 to 31 | $2R$ | 1, 2, 1 |

The [integer check](fourth.py) takes paths between closes of width one and eliminates all loop differences. It forces $h=0$ on A, B and the extensions at 0 and 5. On the extension at 14 it forces $D+F=Z$, so strict order gives $-R<h<R$. On all five, at both priorities of 27, three other gaps equal $D$. They are 86 to 87 at 33, 19 to 20 at 145 and 7 to 8 at 186. The same handling term that a single clock could mistake for extra travel affects all four comparisons.

The reported numbers count increments in the latest credit from each source in 110's causal past. The original registrations and the matching of payments across replays are described in the three-return test. The additional increments on $F$ come from 147 twice and 188 once. On $Z$ the three listed sources are the only ones with increments. All sources in these two extensions already had entries in the earlier past. That excludes the first report of a previously hidden opening count.

## A clock that passes the first three readings

On the extension at 14 start all contact prices at 2,000. Subtract 2,000 from the price from 147 to 184 and add 2,000 from 186 to 145. To keep every base price positive, add 1,000 on entry to 184 and subtract 1,000 on exit. Set only $a_{79}(2)=2000$, keeping the other adjustments zero. The checker constructs consistent dates for **all 4,699 priced payments**, then verifies every precedence in the full books including the unpriced issues. These numbers are witnesses in arbitrary units.

This gives $(X,D,F,Z)=(12000,6000,2000,8000)$. A fixed price of 6,000 per local credit and 2,000 per new credit from 108 reproduces $X,D,Z$ exactly. It gives 6,000 for $F$, three times the required duration. Thus the original assumption about processing time matters even if extra work can only slow a reader.

## Why no other choice of weights removes the fourth discrepancy

Write $x,d,f,z$ for any fixed nonnegative sum of the corresponding delivered increments. Each source in the table satisfies $x+d+f\ge 3z$. All others have zero on the right. Consequently on the extension at 14 a worst relative error $e$ must obey

$$
6R(1-e)\le 3z\le x+d+f\le 5R(1+e).
$$

Thus $e\ge1/11$ even if a larger intake can be faster. The other four purchases retain the original $x+2d\ge3z$ bound from just three intervals. No price transfers between purchases.

On the extension at 14 the four-gap bound is sharp for every admissible $h\ge0$. Use weights $12(R-h)/11,\ 8h/11,\ (8R-4h)/11$ on 110, 79 and 108. The sums are $12X/11,12D/11,12F/11,10Z/11$. These weights use the assumed timing parameters. They demonstrate sharpness, without providing an observer's independent calibration.

Run **python -IBS fourth.py** here. See the [predictions for new purchases](COMPARISON.md). These are tests of a timing hypothesis on matched records. Proper time, independent ranging and the final law remain open.
