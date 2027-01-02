# Three readings on one run

**2a and 2b · Bounded Level 202, seed 1486.** In one example 10 sees a gap of one. Choose read, blank, read. Observer 19 sees one, zero, one above the usual reports. With a gap of three, 19 sees three zeros. The sponsors issue and receive exactly the same payments at exactly the same turn counts in both cases.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-probes) · [Three probes](three_probes.json.gz) · [Work comparison](quiet_work.json.gz) · [Further trials](three_clocks.json.gz) · [One chart](FIT.md)

## Three clocks and a comparison

Repeat the [two purchases](PAIRED_PROBE.md) three times after the same six-unit preparation. For $i=0,1,2$ add $(6n-1)i$ to both receipt thresholds. Start at $114+6s$ at 8 and $117+6s$ at 23. At 23 wait one receipt more whenever the chosen bit $b_i$ is one. These are externally chosen instructions.

For each probe use the gap $g$ read at 10. Write $z_i=b_i(3-g)/2$. The predictions are

* 19 receives payment $K=42+2s+2ni$ on its turn $T=82+4s+(4n-1)i$, with report $K-2+z_i$.
* The latest issue of 40 in that payment's past has turn number $J=T-4+z_i$. Match it directly by [tracing the paid links](last_issue.py), or go through 23 using the table. Add $6s+(6n-1)i$ to the receipt number at 23. The final two columns show how late a start from 40 is possible on each [route](LATER_MARKS.md), in turns relative to $J$.

| Gap and choice | Receipt at 23 | With reversed priority | Via 38 | Via 10 |
|---|---:|---:|---:|---:|
| One, blank | 120 | 118 | 0 | 0 |
| One, read | 121 | 121 | −1 | 0 |
| Three, blank | 120 | 118 | 0 | −1 |
| Three, read | 119 | 118 | 0 | −3 |

In addition 23 has a local check. Immediately after its base receipt $117+6s+(6n-1)i$, look at the four next entries. A payment to 40 followed by three arrivals means one. Anything else means zero. The fourth entry is already in the recorded past of **the previous return** at 19.

The [first 384 settings](three_probes.py) use shifts 0 and 7, $n=2,3,4$, both priorities, both routes, both commands and all eight choices. At each fixed priority, shift and spacing, only these three reports vary across the two sponsors' journals. All eight combinations occur. The [route check](three_clocks.py) also covers 64 additional settings with shifts 2 and 9, $n=5,6$ and choices 011 and 100. The table and the three dates were forecast for these further trials. The local four-entry check is retrospective.

## Does one work scale follow the frequency?

At each test return stop a copy. Pay out from 19 alone to first refusal. The capacity is $396-10s-(10n-3)i$. For a period $D=4n-1$ of 7, 11 or 15 sponsor turns this costs 17, 27 or 37 units per period. It does not scale as the inverse period.

Change the comparison. Stop immediately after 19 issues its triple on turn $83+4s$, then on another copy two periods later. Use both shifts from the first panel and also test $D=19$. The 192 controls include omitting all six later payments, making them with all three choices blank, or making them with all three set to read.

| Period in turns | Cost with later payments omitted | All blank | All read |
|---:|---:|---:|---:|
| 7 | 35 | 34 | 34 |
| 11 | 55 | 54 | 54 |
| 15 | 75 | 74 | 74 |
| 19 | 95 | 94 | 94 |

The saving per turn is exactly $1/(2D)$, even on blank trials. Every bill agrees with 600 plus receipts minus issues. There are $6D$ issues and either $D$ or $D+1$ arrivals. One extra receipt accounts for the entire saving. Move both endpoints one period later and the ledger predicts $5D$ throughout. This last check uses counts only. This is a driven work rate. It gives no independent rest energy or spontaneous oscillation.

Run `python3 -IBS three_probes.py` and `python3 -IBS three_clocks.py` here. With simulator dependencies replace `-IBS` by `-IB` and add `--native` for reacquisition in both traversals.
