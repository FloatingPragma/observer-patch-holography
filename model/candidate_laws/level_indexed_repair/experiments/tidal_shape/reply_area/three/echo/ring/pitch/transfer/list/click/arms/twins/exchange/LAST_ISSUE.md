# When the count stays flat, check what 40 sent

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** In the [six-unit experiment](SIX.md), a phase measured by 10 predicts a change in 40’s receipt count as heard at 19. Waiting one more receipt before the probe spoils that prediction. The observers can recover the phase in all those cases by matching payments and asking a different question. **Did a later issue from 40 reach the second return’s past?**

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=last-issue) · [New records](last_issue.json.gz) · [Original records](six.json.gz) · [Check](last_issue.py)

## One missed prediction

Use the direct route and hold. At receipt 54, observer 10 measures gap one. At 19 the first short gap ends at receipt 21. Compare returns 41 and 42. For each, follow local order and matched payments backwards. At 40 find the last working issue in this past. Working issues are the third payment of each turn, numbered from one. The search uses the eight observers’ signed payments. It never reads a carried count.

| Extra purchase at 8 | Last issues at 40 | Reports heard by 19 | Further issues at 19 before refusal |
|---|---|---|---|
| Threshold 114 | 78 → 79 | 40 → 41 | 401 → 396 |
| Threshold 115 | 78 → 79 | 40 → 40 | 401 → 396 |

With threshold 114, receipt 41 at 40 comes **between** issues 78 and 79. With 115 it follows issue 79. All of 19's own payments are unchanged through 200 turns. Just one report, on return 42, differs.

In general let $u,v$ be the two last issue numbers. Every report carries the greatest known receipt count. All paths from 40 into the first return pass through issues no later than $u$, and there is a path from $u$ itself. Since the issues are ordered at 40, the report equals the receipt count immediately before $u$. Apply the same argument at $v$. The increase is exactly the number of receipts **between** the two issues at 40. It can be zero even when $v=u+1$.

## Predicting the two issues

Use the [same preparation and local clocks](SIX.md#scope-and-reproduction). Write $a=1$ for the route via 3, $c=1$ for switch, and $s$ for the shift. Use 10’s gap $g$ at receipt $54+3s$. At 19 take returns 20 and 21 receipts after the first one-turn gap. From the original trials we predicted

$$
u=78+4s+(1-a)c, \qquad v=79+4s-a(1-c), \qquad v-u=(3-g)/2.
$$

Both issue numbers passed on all **64 fresh settings** at thresholds 114 and 115 plus $6s$, for shifts 3, 9, 15 and 21, both routes, both commands and both priorities. The gap alone predicts their difference. The individual issue numbers use the preparation as well. Across the original and fresh comparisons all 72 matched pairs have identical payment words at 19 and identical bills at both stops. The report differs on exactly the 18 direct holds.

The proposed lower boundary at 112 was wrong. The comparison still worked there. In the extended test at base thresholds 108 through 115, all **256** fresh settings passed. At 116 the eight switches via 3 gave two equal numbers instead of an increase of one. At every tested threshold 10’s reading precedes both returns at 19. For a probe after the reading, require the sample to lie in the signed past of the extra purchase at 8. This holds on all settings from 110 through 116, half at 109 and none at 108.

This explains the missed phase reading by a locally checkable order at 40. Recovering the issue comparison requires pooling signed books. It establishes no elapsed flight time, rate of a distant clock or excitation energy.

Run `python3 -IBS last_issue.py`. With simulator dependencies `python3 -IB last_issue.py --native` repeats both series and service traversals.
