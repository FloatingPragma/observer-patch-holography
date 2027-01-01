# A clock test with three returns through 79

**2b · bounded Level 202 q97.** Observer 110 hears three returns through 79. Can 110 time them by adding up ticks from other observers with a fixed conversion for each?

**No, if the delays between intake closes repeat on the specified contacts.** Under this hypothesis the three durations have ratio $3:1:2$. Even with access to every delivered count, the smallest possible worst relative error for fixed nonnegative weights is $1/11$. Allowing tick prices to vary within a factor $6/5$ suffices for these three comparisons, and any smaller factor fails. This does not select a clock for other intervals.

[Five purchases](../CLOCK.md) · [Predictions](PLAN.md) · [Native comparison](acquire.py) · [Marks](marks.json.gz) · [Signed identities](paths.json.gz) · [Proof checks](check.py)

## Read the three intervals twice

Keep the seed, grants and cut at 18's receipt 57 from the [earlier comparison](../CLOCK.md). Use the notation
$$
 X=[15,16]_{110},\qquad D=[21,22]_{110},\qquad Z=[30,31]_{110}.
$$
The numbers identify intake closes by 110's lifetime receipt count. Compare the same endpoints throughout. The first reading uses only the payment order. The second asks which durations could explain the observed matches under one additional premise.

**Delivered counts.** At each close take the largest receipt number from each source that has reached 110. Increments count newly reported receipts. A signal can carry the latest number on a path from another reader. The following six boundaries and three increments agree in every purchase, at both priorities of 27.

| Source | At 15,16 | At 21,22 | At 30,31 | Increments |
|---|---|---|---|---|
| 110 | 15,16 | 21,22 | 30,31 | 1,1,1 |
| 79 | 23,26 | 32,35 | 45,47 | 3,3,2 |
| 108 | 16,19 | 27,27 | 39,40 | 3,0,1 |
| 75 | 45,49 | 70,70 | 93,93 | 4,0,0 |

Observer 110 kept its own count and directly received the marks of 79 in one registration and 75 in another. The row for 108 uses three matched registrations. Its marks were read at 79, 83 and 147. For each payment to 110 take the latest mark at the sender, match the delivery by ordinal and keep the running maximum. The [native check](acquire.py) verifies both traversals and every signed book against the earlier experiment. The [independent check](check.py) counts earlier receipts along payment paths. The intervals were selected on these books before registering the new pairs. The procedure requires matching separate replays to reconstruct the wider comparison.

**Who else could help?** Between 110's credits 30 and 31 the only new entries in the causal past are entries 38–39 of 110, 53–56 of 79 and 49–50 of 108, counting after the cut. All three readers have already reported before this extension. No earlier mark of another source can first reach 110 through these entries. Every other delivered count therefore has zero increment on $Z$. It can only increase or stay unchanged on $X,D$.

## Twelve books suffice for a contradiction

Suppose the clock adds the delivered increments with fixed nonnegative weights, one per source. Allow a different choice for each purchase. Call the resulting intervals $x,d,z$. Each source in the table satisfies
$$
 x+2d\ \ge\ 3z .
$$
Every other source does too, since its $z$ is zero. The inequality thus holds for any such sum.

Now impose repeatable directed delays between the [matched intake closes](../README.md#a-stronger-test-with-a-fixed-delay-in-each-direction) within a purchase. Use just the 12 readers
$$
 7,16,29,33,48,52,54,75,79,81,108,110.
$$
On every purchase the [signed payments](paths.json.gz) imply
$$
 X+3D-3Z=0 .
$$
Each row gives a weight and two reader-credit pairs. Subtract the first date from the second and multiply by the weight. The weights on each directed contact sum to zero. At the individual endpoints, the terms left over are precisely the expression above. Thus $X+2D-3Z=-D<0$. No positive reference gap permits the proposed clock. On A, deleting any one of these twelve books breaks this linear implication on the remaining contacts. This is a test of the displayed set.

The conclusion tolerates imperfect repeatability. If the largest range of delays on a single directed contact is $\sigma$, subtract that contact's midpoint in the sum. The sum of absolute weights is 170 or 176. Hence $|X+3D-3Z|\le88\sigma$. Even a spread strictly below $D/88$ rules out the whole class of fixed sums. No value of $\sigma$ was measured independently.

## How close can the clock get?

Adding readers 112 and 145 to the path equations gives $X=3D$ and $Z=2D$ separately. The [replay](check.py) eliminates directed delays using signed paths to each close and the equations between alternative paths. Each purchase uses its own equations. Strictly ordered assignments exist by the [earlier fits](../compare.py).

In $D$ units, let $e$ bound the relative error on each of $3,1,2$. Then
$$
 5(1+e)\ge x+2d\ge3z\ge6(1-e).
$$
Thus $e\ge1/11$. Weights $12/11$ on 110 and $8/11$ on 108 give $(36,12,20)/11$, attaining the bound. Without 108 every source satisfies $d\ge z$, hence $e\ge1/3$. Weights $4/3$ on 110 and $1/6$ on 75 attain this second bound. Using only 110 gives the sharp error $1/2$ at weight $3/2$.

**A control that can fit.** Allow each active source a positive price per newly reported receipt ranging from its own minimum to at most $r$ times that minimum. Take the sums at those minima, $x_0,d_0,z_0$. An exact fit requires
$$
 5\ge x_0+2d_0\ge3z_0\ge 6/r .
$$
For equality at $r=6/5$, price the three 110 ticks at $1,1,6/5$. Price the three newly reported 108 ticks on $X$ at $2/3$ apiece and the single one on $Z$ at $4/5$. Without 108 the minimum factor rises to two by $d_0\ge z_0$. Use 110 prices $2,1,2$ and a fixed $1/4$ on 75. These examples fit only the named gaps. They supply the prices by hand.

Run `python3 -IBS check.py` here. With NumPy and the native compiler, `python3 -IB acquire.py` repeats the registrations. The test excludes one class of clock conversions under a stated response hypothesis. Delivered marks can still identify a preparation, and a clock can use history or other comparisons. The allocation of a response between handling and travel remains open.
