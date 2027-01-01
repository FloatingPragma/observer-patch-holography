# The same work gives left at 38 or right at 57

**2a and 2b · bounded Level 202 · seed 1479.** In the [two-arm experiment](README.md), change only 40’s initial door from local slot 1 to slot 0. Keep the purchase copies, the unloaded control and every other setting. Worker 40 has one return door in three. The other two go to collection. Thus the reply fraction over complete turns stays exactly one third.

| Extra 65,537 units at | Issues at 8 | Issues at 23 |
|---|---:|---:|
| 8 | 104,354 | 13,612 |
| 23 | 13,611 | 104,356 |

These four totals match exactly in both loaded settings. Both copies give 8 and 23 the same first 25 single-grant books. **Grant 26 distinguishes them at each terminal.** With 3,000 extra at 19 alone on fresh copies the original setting predicts an extra left receipt at intake 38. The new setting predicts an extra right receipt at 57. Both agree with 8’s withheld books at both priorities. The date counts receipts from 19 through intake close. No elapsed reading outside 8 enters.

## What if they keep every letter?

At **8 alone**, all 143,171 entries on the first purchase and all 27,222 on the second match exactly between settings. Even retaining their order and all 25 early prompt books leaves both outcomes possible. Entry 55 in the concatenated prompts, during grant 26, separates them. The two busy books at 8 first differ at entry 100, or 99 with reversed priority.

At **23** the purchase funded by 8 differs at entry 11. Its own purchase differs at entry 9 or 7 depending on priority. Sharing the full purchase books therefore distinguishes this pair. The purchase and prompt records are comparisons on identically prepared copies. The free observer has no earlier entries from these purchases on that same copy.

We found the pair by searching the starting positions after the [first trials](PLAN.md), then ran the changed setting in the native engine with both traversals. This is a control for inferring a response from total work. It does not claim identical full purchase histories or a change in the path length. Run `python3 -IBS matched.py` for the [new books](shifted.json.gz) and `python3 -IB matched.py --acquire` in the repository environment to repeat the acquisition.
