# Can one exterior launch measure the missing entropy?

**2a and 2b · OW-26 and OW-27.** Three nearby groups can tell which of three purchases was made. Yet on every purchase they divide the possible next launches into **exactly the same classes**. The Shannon entropy of their complete reports about one launch gives zero source contrast, for any common probabilities of the launches. A single observer need not have this property.

[Native archive](aperture.json.gz) · [Acquisition](acquire_aperture.py) · [Exact comparison](aperture.py) · [Source moments](TRACE_MOMENT.md)

## What should distinguish the two accounts?

Use the [265 initially empty loads](WORK_LOAD.md) on bounded Level 202, seed 1477, placement zero. North admits 187 units. Low omits one at 1739. Inside moves that unit to 1574. North and inside both fill the same 187 stations. Relative to low, north fills just one extra station, 1350. This differs from the [private additions](THIRD_GRANT.md).

Take the three closed radius-13 groups centred at 1338, 1116 and 1580 in the contact chart. Sum $169-|x-c|^2$ on the changed units inside each disk. The three sums are $26K$. The even contrast is $K_0-(K_++K_-)/2$ and the odd one is $K_+-K_-$.

| Change and proposed source | $26K_0$ | $26K_+$ | $26K_-$ | 26 times even | 26 times odd |
|---|---:|---:|---:|---:|---:|
| North less low, admissions | 126 | 105 | 141 | 3 | −36 |
| North less low, stored jobs | 22 | 25 | 13 | 3 | 12 |
| North less inside, admissions | −34 | −52 | −16 | 0 | −36 |
| North less inside, stored jobs | 0 | 0 | 0 | 0 | 0 |

Only the changes must lie inside all disks for this comparison. The full stock extends beyond them. If the [flat first law](../../../experiments/tidal_shape/DISPLACED.md) applies with equal positive energy per unit, common length calibration and unchanged supports, the odd to even ratio on north less low must be **−12** for admissions or **+4** for stored work. An independently measured corrected entropy or area could distinguish them without fitting an overall scale.

## All 5,950 choices and silence

On each cleared copy before top-up the laboratory secretly gives one unit to any one worker outside the union, or none. Compare reports through the next supplied clearance. Every observer uses the order of issues and receipts on its own book. Include the complete incoming reports, even discarded information, and reports sent, with the mask, both clock marks and all ten pair pages. Pool by observer. The groups contain neither 0 nor 5. We use no order between unrelated books and no elapsed duration for an empty book.

From the earlier signed words reconstruct the next door and initial vacancies. One extra unit makes a single path until it fills a vacancy or reaches collection. Advancing each used door in its fixed cycle computes every path exactly. Only **39** launchers can reach the union on any of the three purchases, the same 39 for each. We ran all 39 natively on all three preparations with both intake priorities and both traversals. All other launches give the empty regional word. The archive keeps one of each pair of identical traversal results. The replay checks the signed words against the predicted paths and packet marks.

| Group centre | Distinguishable classes including silence | Sufficient local books |
|---|---:|---|
| 1338 | 12 | 51 on its inner rim |
| 1116 | 16 | 51 on its inner rim |
| 1580 | 11 | 51 on its inner rim |

Index every launch by the first launch with an identical report. **The entire index vector agrees across purchases** within each group at fixed priority, even using only signed contact slots at rim workers with a neighbour outside the group. The actual messages may change. Comparing individual workers in the union of the three groups with north, 106 have different partitions for low and 67 for inside.

For any common distribution of launches the probabilities of the classes are therefore unchanged, as is their entropy. Pooling whole groups takes the common refinement and preserves this conclusion. Earlier records in each group distinguish the purchases since the 145 interior workers start and end full, so their issues less receipts recover the admissions. If the purchase is also random and included in the history, its entropy adds equally at each centre and cancels in both contrasts.

Before top-up, for this launch ensemble, both the even and odd responses vanish for each purchase difference. For north less low both source accounts require a positive even response. The odd responses in the table have opposite signs. This excludes the Shannon entropy of the stated reports alone, or orthogonal labels with zero additional entropy inside each sector. It leaves other preparations, entropy within sectors and independently justified boundary corrections open. The contact disks still require a physical volume interpretation.

## A control that can change the reading

On separate copies top up all loads **before** probing. At a public setting choose a fair launch or silence. The entropy of each group's new report in bits is its hit indicator. Compute twice the even contrast at each setting, then subtract low and inside respectively from north. Across all exterior settings the two differences are

| Pair | Settings |
|---|---:|
| (0, 0) | 5,921 |
| (−1, −1) | 17 |
| (+1, +1) | 1 |
| (0, +1) | 11 |

At 3104 north reaches all three groups while low and inside both miss only 1116. Equal stored jobs can give the same apparent signal as removing one job. These are responses **after** spending the reserves. Six selected post-top-up settings checked the path calculation natively, giving $(39+6)\times3\times2\times2=540$ native trials in total. The exhaustive counts use the single-path recurrence.

Run **python3 -IBS aperture.py** here. With the law's NumPy environment run **python3 -IB acquire_aperture.py** for the native comparison.
