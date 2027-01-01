# Same eight U readings, opposite predictions for C

**2a · A test of the laboratory that chooses when to read.** Two rules predict the same four U signs on every one of eight trials for every matched start. One needs 33 retained values and the other fits in 32. Change only C's question on trial four. On **280 starts per book** the earlier public readings now let C predict opposite answers for its seventh U receipt.

[Signed payments](../long.json.gz) · [Waiting rule with room for two returns](../returns/README.md) · [Exact replay](check.py) · [Without a round number](ONEBIT.md)

## What the readers do

Use the same positive L, first masks on four fresh groups, conversion, one deposit of 1,760,000 at 7 and seed 1477. At observer 0 count receipts from 7. Include every start 513 through 524,800 on Level 2 and bounded Level 202 at both priorities. Keep the product of four signs, writing 1 for positive. The reading at width five for C is outlet 32935937 on U and 32671746 on straight V. Record mask 7 as negative and 3 on U or 5 on V as positive.

1. In the calibration all four readers take U. Both rules give the entire independent product distribution through trial eight on each book. Even the **individual** signs agree between the two rules start for start. Individual signs need not be independent.
2. In a separate comparison, on the fourth trial only, C uses straight V. Feed the actual four-sign product to the same rule. All questions on trials one to three and five to seven remain U. At trial six the readers know whether the first six products were **010111**. This happens on 4,048 starts under either rule.
3. Within that group, did C see positive U on trials one, three and five? Exactly 280 starts qualify. Before seeing the seventh answer, C now has the following predictions. The offsets are measured from each starting receipt.

| Rule | Seventh offset on this history | C reads mask 7 | C reads mask 3 |
|---|---:|---:|---:|
| 33 retained values | 7,816 | 280 | 0 |
| 32 retained values | 11,566 | 0 | 280 |

The condition uses only earlier answers. This control was selected from the phase formula before its replay on the books. It tests these **two specified rules**. It does not infer a memory size just from C's result. The control changes a setting and makes no claim of continued independence. If the observers already share the receipt numbers, the change of date itself distinguishes the rules.

## What the memory bound counts

The laboratory receives a live product bit. Its stored value, the round number and the live bit determine the next gap and the new stored value. A supplied countdown delivers the next reading, then clears. The decision has no access to the start, phase, total time, previous wait or additional randomness. The table counts memory values available between readings, excluding the round and countdown. Keep the indicated waits through the seventh reading. The gap to the eighth can be redesigned. Require every eight-product string with $k$ positives to occur exactly $8\cdot 3^{8-k}$ times.

| Which first seven dates? | Minimum values | Longest span of the exhibited eight readings |
|---|---:|---:|
| [Original short waits](../gaps.json) | 34 | 159,327 |
| [With two returns](../returns/waits.json) | 33 | 122,257 |
| Same, except the gap to seven after 010111 | 32 | 122,257 |

All three rows use new final decisions. The comparison of identical U records concerns the **last two rows**. The original nine-reading rules are separate tests.

## Why five bits cost exactly 1,152 changed dates

Let $i$ be the first six product bits read as a binary integer, oldest first. For each possible live seventh bit $c$, form the set of phase shifts at which the eighth sign is positive on exactly a quarter of this group's starts. There are $2^{17}$ shifts to check. The [counter](../../README.md#why-three-and-why-these-gaps) advances by an odd step, so every shift is reachable by a positive wait, including zero shift by a whole period. For each set the [reader](check.py) counts two translated intervals using integer prefix sums.

If codes $i,j$ share a memory value before sign seven, they must admit a common final shift for either live bit. All six-bit prefixes and both extensions occur. For the two-return rule the reader checks all 528 pairs of these 33 codes. Every pair fails at least one intersection.

```text
0–10, 12, 13, 15–20, 23, 30, 32–35, 38–41, 48–50, 58
```

Thus if the first six dates are fixed, any controller with at most 32 values must change the seventh date for at least one code in this list. Otherwise those same 33 incompatible histories persist. **Every code on the list has at most four positives.** Each therefore covers at least $524288\cdot 3^2/4^6=1152$ starts. A sign-only decision assigns a common date to the whole code.

One change attains this lower bound. For code 23, or 010111, change the gap after the sixth sign from 1,263 to 5,013. Its 1,152 starts retain the same U signs at seven. The other 32 incompatible codes are unchanged. The check also verifies the separate 34-code obstruction for the short waits.

## How to attain the bounds

Through trial five keep the earlier product bits literally, using at most 32 values. With the sixth live bit, choose the wait to seven and keep only the class of $i$ from the table below. Codes outside the table have their own class. For each class take the earliest common wait to trial eight, subject to the floor of 1,233 for the two-return experiment.

| Codes sharing a value | Wait after negative | Wait after positive |
|---|---:|---:|
| 11, 14, 21, 25, 27, 29, 31, 42, 44, 46, 52, 54, 56, 58 | 85,070 | 24,498 |
| 15, 43, 45, 47, 51, 53, 55, 57, 59, 61, 63 | 5,666 | 1,258 |
| 24, 26, 28, 30 | 2,092 | 1,432 |
| 50, 60, 62 | 1,294 | 1,606 |
| 37, 38 | 3,630 | 1,956 |
| 17, 36 | 1,966 | 1,290 |
| 4, 22 | 3,423 | 3,423 |

These classes plus the singletons give 33 values. In this rule code 23 always waits 1,335 for the eighth reading. After changing its seventh date, merge code 23 with code 12 and wait 8,849 after either sign. This gives 32 values. The other final waits stay the same. For the short waits the six shared classes are listed in `GROUPS` in the reader, with minimum gap one.

On code 23 with U throughout, the eighth offset moves from 9,151 to 20,415. The replay checks all four U answers at both changed dates. Even though every U agrees, a separate straight V at C on the seventh reading would flip on all 1,152 matched starts. Its unpaired frequency stays half under either rule. The changed fourth question above gives a test using earlier signs within each comparison.

Run `python3 -IBS check.py` here. The archive supplies source payments and the 192 paid detector releases. The lab supplies the conversion, counters, detector copies, choice of settings and use of the product for timing. The source and detector do not yet exchange those products by a measured physical channel. This result bounds a controller for these protocols. It does not bound the memory of the microscopic repair law.
