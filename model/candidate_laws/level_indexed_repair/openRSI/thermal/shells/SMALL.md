# Which clock marks have to survive a short purchase?

**2a and 2b · Opening 1486 · Conditional clock test.** On the [eighteen purchases](EARLY_PLAN.md), the mark at observer 8's third receipt no longer suffices. Even remembering both the second and third leaves a contradiction. For the corrected counts a clock works using **the second and fourth receipts at 8**. Each of those two readings is necessary if only 8 can add readings of 40's mark. For raw receipt counts, even all the marks from 40 at 8 leave a contradiction. Two extra comparisons at 23 restore consistency with payment order.

[Archive](early.json.gz) · [Native acquisition](acquire_early.py) · [Exact checks](small.py) · [Eleven purchases and the origin-shift control](BOUNDARIES.md)

## Which records and dates?

Use command, route and shift zero, thresholds 113 and 118, both priorities. Buy X units at 3 and $1040-X$ at 10, with $X=0,1,\ldots,7$ or a multiple of 104. Include every signed posting. Match a payment by its directed ordinal. Brackets count receipts after the opening cut.

Keep the [stationary timing assumptions](BOUNDARIES.md#what-is-being-timed), including **simultaneous starts** and a distinct closing boundary after the postings. The full duration at u is $k_u\sqrt{N_u}$, with fixed positive gain. Use either the actual receipt count or the corrected count $a_u+b_u X/104$ throughout, with

| u | 19 | 8 | 21 | 38 | 23 | 10 | 3 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| a | 96 | 288 | 189 | 279 | 648 | 409 | 579 | 216 |
| b | 12 | 36 | 9 | −9 | −36 | 17 | −17 | −12 |

At each site require equal elapsed readings for identical local prefixes. Include private grant amounts at 3 and 10, the archived peer marks at 19 and 40 and signed peers everywhere. Here are four further yes-or-no questions. Take each reading on the indicated receipt and retain it thereafter.

| Question | Receipt | Yes if the latest delivered mark is | Yes on this panel |
|---|---|---|---|
| A | 8[2] | from 40 above 122 | $X\le 2$ |
| B | 8[4] | from 40 above 123 | $X=0$ |
| C | At 23, a receipt from 38 among 7 and 8 | from 19 above 121 | $7\le X\lt 1040$ |
| D | At 23, a receipt from 10 among 11 and 12 | from 19 above 121 | $X\ge6$ |

These tests use the threshold and the local record. The last column is the answer checked afterwards. At $X=1040$ there is no C receipt. The other entries occur once per trial. The [native acquisition](acquire_early.py) reads A and B directly and checks B against its delivery to 19. See [the forecast and follow-up](EARLY.md). For B the next posting sends a payment to 19[2]. Its earlier mark was at most 122, so the archived answer at 19[2] gives the same test above 123. For C and D the payment predecessors establish whether any post-cut receipt at 19 reached 23. The replay infers these readings by the [mark propagation rule](../../../SPEC.md). It has no separate instrument readings at 23.

## Three comparisons decide the minimum in this menu

Write $t_u$ for the elapsed local reading divided by its fixed gain. Each path from u to v in one trial requires $t_v\gt t_u\sqrt{N_v/N_u}$. Switch trials at a receipt only when its history up to that point agrees. If the product of the count ratios around such a chain reaches one, the starting date would have to exceed itself. The replay checks every path and every prefix equality below. Numbers above arrows give X. The first and third marks from 40 at 8 are allowed throughout, even when A or B is omitted.

**A is necessary.** Use reversed priority.

```math
23[8]\xrightarrow{0}8[3]\xrightarrow{5}23[6]\xrightarrow{936}38[2]\xrightarrow{1}23[8].
```

Without A all dates transfer, even with B, C and D. At 8 the first and third readings agree and the second differs. The count product is $3553/2511$ raw and $27945256/19864521$ corrected. Both exceed one.

**Either B or D is necessary.** Put $r=0$ on ordinary priority and $r=1$ on reversed priority.

```math
23[11+r]\xrightarrow{0}8[4]\xrightarrow{1}19[2]\xrightarrow{7}38[2+r]
\xrightarrow{936}21[3]\xrightarrow{6}23[11+r].
```

Without B and D the count product is $897940/451341$ raw and $4001948/2021151$ corrected. Both exceed $(7/5)^2$. In particular, when 23 retains only C or its signed history alone, **8[4] must be dated over 40% later at X=0 than at X=1**. The first three marks at 8 are identical across that pair. This forces B when only 8 may inspect further marks.

**Raw counts also require C.** Use either priority.

```math
23[8]\xrightarrow{0}8[3]\xrightarrow{2}19[2]\xrightarrow{5}21[2]\xrightarrow{7}23[8].
```

All marks at 8 through receipt three agree between 0 and 2. Even B would be too late. Without C the raw count product is

```math
\frac{288}{648}\frac{96}{287}\frac{188}{96}\frac{646}{188}=\frac{2584}{2583}>1.
```

The corrected product falls below one. This particular contradiction depends on using the actual counts.

## Checking sufficiency on the complete histories

One table using **A and B** works with corrected counts. One using **A, C and D** works with raw counts. The three comparisons prove the respective minima of two and three questions within this menu. They leave other choices of instrument open.

For each fit merge equal local prefixes across all 36 histories. Use the [integer construction](BOUNDARIES.md#how-the-two-fits-are-checked) with no offsets. In the corrected fit multiply every count by 104 when testing ratios. This clears denominators and leaves the ratios unchanged. Run **python3 -IBS small.py** to verify every strict inequality. There are 191,231 prefixes for the corrected fit and 191,532 for the raw fit, with 97,286 matched payments in each. All 251 distinct closing prefixes determine their own duration and occur nowhere as continuing prefixes. The lookup can reserve a final wait.

These checks fit the order of the records on this panel. The gains, alignment, conversion of receipts into elapsed time and physical delays remain hypotheses. The [partial-turn test](CANCEL.md) rules out the raw clocks in the fixed-radius vacuum comparison. The [520 and 521 test](HIDDEN.md) limits how far corrected counts can be recovered from the same local inputs.
