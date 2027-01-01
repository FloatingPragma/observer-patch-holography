# Predicting the intervals without using the three forward delays

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Remove every timing equation on **170 → 131, 131 → 96 and 96 → 69**. Under the short-wait assumption on the remaining directions in sixteen books, 96 and 69 must still agree on both intervals, with the second lasting $13/2$ times the first. On S75 one further reading between 100 and 135 would tell 170 how far its first interval differs from theirs. The second differs by the opposite amount.

[Exact replay](withheld.py) · [The three payments](BRIDGE.md#one-reading-to-test-an-open-ratio) · [Four purchases](THIRD.md)

## What is withheld

Use the [base and S33, S54, S75](REPORTS.md#what-each-observer-has) after 18[57] on opening A. Keep the signed order, including which payment closes an intake. Withhold **all** delay assumptions on the three named directions, even for other payments. The reverse directions remain available. This is a retrospective test of the timing equations on completed books.

For each remaining payment use the [short-wait comparison](WAITING.md#what-the-observers-compare). Take the first three issues after an intake close, before the next receipt. Compare elapsed times between the sending and receiving closes, including handling. Keep only payments with at most one later payer in the receiving intake. Assume equal positive delays within a purchase for identical directed contact, issue position and list of later payers. Use fixed positive conversions of local units within that purchase.

Let $(a_u,b_u)$ be the consecutive intervals at observer $u$ between its three credits.

| Observer | First | Middle | Last |
|---:|---:|---:|---:|
| 170 | 20 | 23 | 35 |
| 131 | 29 | 31 | 46 |
| 96 | 53 | 58 | 79 |
| 69 | 59 | 62 | 84 |

With the eleven earlier books these eight intervals can vary independently near a feasible assignment. Add **27, 44, 67, 98 and 133** to 46, 69, 71, 77, 96, 100, 131, 135, 168, 170 and 174. These five were selected on these purchases. The same assumption now covers additional payments.

[The test with another unit at 54](ROUTE.md) finds fourteen exceptions to the predicted ratios on 126 eligible trials. The total spans still agree and six readings at 69 determine both intervals at 96.

## A measured difference transfers to 170

Write $[i,j]_u$ for the interval from credit $i$ to $j$ at $u$. Each row compares two payments on the same directed contact and issue position. One reaches the receiving close directly. The other waits for the indicated payer. Subtract the first delay from the second. The result uses intervals only, so origins cancel.

| Difference | Issue | Direct to close | With one later payer | Later payer | Interval comparison |
|---|---:|---|---|---:|---|
| $X$ | 1 | 96[45] → 131[25] | 96[98] → 131[62] | 168 | $[25,62]_{131}-[45,98]_{96}$ |
| $Y$ | 2 | 96[47] → 131[26] | 96[62] → 131[37] | 168 | $[26,37]_{131}-[47,62]_{96}$ |
| $Z$ | 2 | 100[55] → 135[30] | 100[64] → 135[37] | 170 | $[30,37]_{135}-[55,64]_{100}$ |

On all four purchases $a_{96}=a_{69}=a>0$ and $b_{96}=b_{69}=13a/2$. Consequently the three withheld 96 → 69 delays must agree, even though the first payment has a different label. The remaining comparisons are exact.

| Purchase | $a_{170}-a$ | $b_{170}-13a/2$ |
|---|---:|---:|
| Base | $X$ | $-Y$ |
| S33 or S54 | $X$ | $-X$ |
| S75 | $Z$ | $-Z$ |

Thus S75 already fixes the total span at 170 relative to 96. If 100 and 135 measure $Z=0$, the three **combined** delays from 170 through 131 to 96 must agree. A positive $Z$ instead puts the middle reading later at 170 as a fraction of its span. Both outcomes can be checked without choosing a common clock origin. Comparing the differences in the table requires calibrated relative units. Neither the short-wait premise nor the values of these differences are established by the signed order.

### Why the two legs remain open

At both 131[31] and 131[46] the intake consists of the single receipt from 170. Just one issue follows before the next receipt, to 96. Moving either close by a small amount changes the two incident delays by opposite amounts. All other close-to-close delays stay fixed. Even with the additional equalities above, the two changes can be made independently. Additional books alone cannot fix those two dates in a strictly feasible extension under this rule while both directions stay withheld.

### Exact checks and minimum

Run `python3 -IBS withheld.py` here. Subtract delays within each retained label and eliminate the resulting rows over the rationals. The replay verifies the displayed identities and counts the independent interval readings left after elimination. The sixteen books leave five on the base and four on each addition. These consist of $a$, the two gaps at 131 and the independent differences in the table. The [adjusted handoff dates](ELEVEN.md#what-the-timing-assumption-buys) give a strictly feasible example with unit delays. Any sufficiently small perturbation preserving the equations preserves strict order, so the remaining freedom is real.

To force both gaps at 170 to equal those at 96 on **every** purchase, consider a fixed list of extra tests equating a delay with one later payer to a delay with none, at the same contact and issue position. Each test specifies the later payer on a retained direction within these sixteen books. Keep the same list across purchases and allow distinct durations on different purchases. Under the other equations one representative of each label suffices. On the base the two gap differences are independent. If two tests forced both differences to vanish, their rows after elimination would have to span exactly those two differences. Exhausting the available labels leaves only $X$ and $Y$ as nonzero rows in that span. Together they still leave the S75 difference free. **Three tests are necessary in this family**, and $X=Y=Z=0$ suffice. On S75 alone $Z=0$ suffices.
