# Could one observer already tell at P1?

**2a/2b · OW-03 and OW-30.** No single one of the 52 panel observers
can distinguish equal outer launches from opposite ones at P1, even
with the extra histories defined below. At P2, **D could tell both
launches** with that extra information. The [two-grant test](../PLAN.md)
reads actual local payments. Its strongest comparison against the richer
information is at P1.

Fix the middle launch, mounting and scan. Compare equally weighted
**ff/oo** and **fo/of** among the outer launches. Use the original
undisturbed copies. P1, P2, … are the saved cuts on successive primary
receipts of the central reader. They are not dates shared by all observers.

## Giving a receipt its sender's history

The signed book holds local issues and receipts. In a retrospective
comparison, give each internal receipt a copy of the sender's local
history through that issue, including earlier copies. Include each local
launch ticket and its two endpoints. Match ordinary payments by direction,
ordinal and payload. At the panel boundary retain the local entry only.
There is no access to a global launch list, unrelated books or paths
through unrecorded stations. These copies are a proposed exchange of
records. The original payments do not carry this archive.

At P1, 11 histories distinguish only the left launch, 12 only the right
and 29 neither. Each observer therefore has exactly the same distribution
in the two mixtures. Even giving each observer its own **entire future
free book** alongside its P1 history preserves this equality. These checks
also pass when each sender shares its opening balance and next door.
Two observers comparing launch tickets can trivially distinguish the
mixtures. D issued a launch ticket exactly for left o and right B issued
one exactly for right f.

| Middle choice | Both signs at P1 | P2 | P3 | P4 and later cuts |
|---|---:|---:|---:|---:|
| Blank | 0 | 8 | 35 | 52 |
| First | 0 | 10 | 35 | 52 |
| Opposite | 0 | 10 | 37 | 52 |
| Double | 0 | 12 | 37 | 52 |

Each cell counts histories distinguishing all four choices. At P3 three
additional observers distinguish three cases each. Both scans and both
mountings give the same counts. The final cut is P4 on complete Level 5
and P6 on bounded Level 202.

## Where the two histories meet

Here are the first receipts that distinguish all four choices when
neither the preceding local record nor the incoming copy did. Brackets
count local signed entries from one after launch. Two entries in a cell
are separate causal meetings, with no assumed ordering between stations.

| Middle | Bounded Level 202 | Complete Level 5 |
|---|---|---|
| Blank | 65165[8], 65178[5] | 1995[8], 2032[5] |
| First | 65166[6], 65178[4] | 1998[7], 2032[4] |
| Opposite | 65183[5] | 2039[5] |
| Double | 65166[5], 65183[4] | 1998[6], 2039[4] |

At D the first distinction comes with the **second payment** from
65163 or 1993. Trace right B's launch record along these six directed
payments, numbered 1, 1, 1, 1, 2, 2 on their respective links after
launch.

    65158 → 65155 → 65176 → 65183 → 65178 → 65163 → 65252
     2046 →  2043 →  2036 →  2039 →  2032 →  1993 →  1616

That receipt is D's entry 9 on Level 202 and entry 8 for left f or 7
for left o on Level 5. Immediately before it, both right choices are
still possible. Run **python3 -IBS read.py** for the [exact comparison](read.py).
