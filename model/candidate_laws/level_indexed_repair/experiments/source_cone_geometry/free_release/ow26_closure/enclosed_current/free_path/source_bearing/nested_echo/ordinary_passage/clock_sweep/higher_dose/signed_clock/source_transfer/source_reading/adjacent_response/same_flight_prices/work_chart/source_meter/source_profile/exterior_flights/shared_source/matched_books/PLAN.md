# Can a new probe distinguish panels even when the launcher’s whole preparation book matches?

Use the bounded Level 202 q97 opening, seed 1477. Make one copy of each of the sixteen preparations in [the forecast](forecast.json). In each tuple the three independently admitted amounts go to 5, 12 and 25. Every trial has equal exposure within its panel. All preparations are distinct from those in the [earlier six-case test](../PLAN.md).

| Panel | Purchases at (5,12,25) | Forecast of the probe reaching 67 first* |
|---|---|---|
| A | (1,4,3), (2,2,0), (2,2,3), (3,1,2), (3,1,4), (3,5,1), (4,4,0), (5,3,1) | 2 of 8 |
| B | (1,4,4), (2,3,3), (2,5,1), (3,1,0), (3,2,2), (3,2,3), (4,4,1), (5,1,0) | 1 of 8 |

*Launch the same single free grant from 27 on each copy after the source clears. Score one if 67 receives it before any of 5, 12 or 25. Run the whole flight through rest. In both panels two predicted flights reach rest without entering any of the four homes, scoring zero. For a first receipt record the prefix, the receiving home’s own credit and its following issue, if present. Acquire in both service orders and check every paid transfer against the frozen route. No proper duration is assigned to a transfer count.

Each home in 18, 27, 44, 67 and 108 has the same complete **distribution of its own preparation words** across panels. Each donor has the same amount distribution. Total budgets in each panel sort to 4, 6, 7, 8, 8, 8, 9, 9. The entire older free flight from 52, including its joint books at all visited homes, has the same distribution too. Check these equalities against the original [source books](../../../books.json.gz) and [old probe books](../../books.json.gz). Equality of the marginals equates the panel means of every sum of separate functions of these readings, whatever functions an observer chooses. The unequal forecast therefore tests information missing from that whole additive account. A joint reading can vary across panels.

**Positive control for an individual observer.** Donor 12’s detailed source word is outside the matched set. Across all 216 archived source purchases it takes 207 distinct values. A lookup from those old words to first-passage predictions of the calibrated route gives 53 positive word values, each unique to its preparation. Test its classifications on the sixteen new flights as well. This control prevents crediting the result to correlations inaccessible to every local observer or identifying those correlations as the mechanism of gravity. The older flight from 7 was also outside the matching requirement. Panel frequencies refer to the chosen exposures.

Run `python3 -IBS forecast.py` to verify the complete registered predictions and all matching constraints. Acquire new native flights after publication of this file.
