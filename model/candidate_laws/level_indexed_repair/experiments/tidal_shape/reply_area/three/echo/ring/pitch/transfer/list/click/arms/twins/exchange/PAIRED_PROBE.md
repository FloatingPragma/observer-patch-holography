# Two sponsors can read one phase in a single entry

**2a and 2b · bounded Level 202, seed 1486.** Keep observer 19 registered with 40. Both pay the same amounts at the same local dates. Moving a purchase at 23 by one receipt makes exactly **one** entry in their combined journals sensitive to the relative timing at 10. One bit describes the choice between the two possible responses even if the sponsors later choose their tests adaptively.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=paired-probe) · [Records](paired_probe.json.gz) · [Recount and acquisition](paired_probe.py) · [Three successive probes](THREE_PROBES.md)

## A local choice at 23

Use the [opening and clocks](SIX.md). Call the direct route $a=0$ and the route via 3 $a=1$. At 10 count the receipts from paying 23 to paying 3. At receipt 18 the last four complete intervals are $1+2a$. Each train has period three.

Use the same six units as before, at receipt $30+3s$ or twice that threshold at 8 and 23. Hold ($c=0$) gives one to each worker. The new switch ($c=1$) gives both units of 10 and 3 to 3 on the direct route and to 10 on the other. **This control uses the route.** Holding alone tests both phases without that information. The earlier [fixed switch](SIX.md) remains a different experiment.

At 10 the latest complete gap on receipt $38+3s$ is now $g=1+2(a\mathbin{\rm XOR}c)$. The last four complete gaps on each of receipts 54, 80 and 96 plus $3s$ agree with it. Both trains retain period three on these checks. The first confirmation precedes both probe purchases in the matched contact order.

Give 8 one further unit at receipt $114+6s$ and 23 one at $n+6s$. On 19's receipt $K=42+2s$, subtract $K-2$ from the reported receipt count of 40.

| Base threshold $n$ | Result for gap one | Result for gap three | Other change |
|---|---:|---:|---|
| 117 | 0 | 0 | None |
| 118 or 119 | 1 | 0 | None |
| 120 | 1 | 0 | On gap three, 40 receives its $(K-1)$st payment a turn later |

For the first two rows removing that one report leaves identical expanded journals at **both** sponsors, through 200 turns. The unit always gets spent. At 23, just after receipt $117+6s$, find the payment to 40. Count receipts from there to the next payment to 10 and separately to the next payment to 40. The first count is three exactly when 19 reads one. The second is four exactly for the extra delay at 40. Both forecasts use events in the respective recipients' recorded pasts.

## Why two classes suffice on this menu

Fix shift, priority and registration. Look just after both sponsors have issued $48+4s$ triples. All six initial grants have taken effect and neither probe has been bought. The sponsors' signed prefixes and reports agree across the four preparations. Observer 10 already has the earlier local gap.

1. From the eight signed prefixes reconstruct each remaining stock by adding grants and receipts and subtracting issues. Recover the next door by cycling from the opening. Count every type of local contact. Along each matched payment carry the greater of the two known counts for each sponsor, advancing the receiving sponsor's own count. [The check](paired_probe.py) finds identical results within each gap class.
2. At this boundary the next service side agrees and the sponsors are active. In the [ordinary service](../../../../../../../../../../../../../service.c#L32-L118), equal stocks and doors give equal issues. Fixed priority gives equal intakes. The two known counts update identically. Contact counts give the same successive ordinals and versions. This opening has no labels and the sponsors have no direct link. Thus the same next grants and service preserve the equality.
3. Induct for any finite continuation on these eight participants, within allocation limits. A controller using the two sponsor journals and new signed contacts makes the same choices on matching histories, including when to stop. Condition on the same coins if randomized. A policy consulting old private worker journals, earlier grant identities or a different registration is outside this statement. With 10 registered instead, 19 already reads 3 or 0 on receipt two according to the route.

The 118 operation separates the two classes. Hence one bit of **preparation information** is necessary and sufficient given the common setup. The apparatus still needs clocks, routing and memory. For any mixture with weight $p$ on gap one, the distribution of a whole accessible transcript is $p R_1+(1-p)R_3$, where $R_g$ is its distribution for gap $g$. This covers joint and sequential comparisons. It leaves no extra observable phase between the two gap classes at fixed $p$ on this menu. The timed phase *within* each preparation is measurable. [A quantum representation of those readings](FIT.md) is possible.

Run `python3 -IBS paired_probe.py` here for the 160 settings, both priorities, shifts 0, 1, 5, 12, 18, both routes, commands and four thresholds. With simulator dependencies, `python3 -IB paired_probe.py --native` also rebuilds the alternate registrations, full and masked journal digests and both service traversals.
