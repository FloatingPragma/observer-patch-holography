# Can 0 predict the joint reading without seeing 7’s book?

**Yes for these two branch shapes.** The six work lengths and even
the number of replies coincide. The order of replies heard by 0
selects the [joint entropy](../LIMITS.md) and predicts the pair
counts up to interchanging the two child labels. This takes at most
**37 binary answers** for an unknown legal starting phase.

[Predictions before the follow-up](PLAN.md) · [Signed journals](probe.json.gz)
· [Independent reader](order.py) · [Native replay](acquire.py)

## One detector

From the same clearing as [the survey](../README.md), admit one
unit at **0** and allow all payments to finish before the next.
Repeat 144 times. When 0 pays 7 read just the next entry in 0’s
book. A receipt from 7 is a one. Another issue is a zero. The
tree has only one way back to 0 and no other unit is in flight.
If the unit does not return it reaches the collector and 0 next
issues on a fresh admission. The 144 grants ensure at least 144
issues, enough for the first 47 questions and their next entries.
No equipment dates or other observers' clocks enter the detector.

## The simple test and the shortest guaranteed prefix

For a simple test put the first 47 answers in a ring. For each one
look 18 places ahead. Count how often there is another one. Both
openings have exactly 21 ones. The lag was chosen by searching the
two branch models before these new probes.

| Working branches at 7 | Legal branch starts | Different answer words | Count at lag 18 | Measured in each trial |
|---|---:|---:|---:|---:|
| A, leaf and fork | 141 | 94 | 11 | 11 |
| B, two chains | 987 | 517 | 19 or 20 | 19 |

Only 7 and its descendants matter until the unit comes back to 0
or exits. The [reader](order.py) enumerates every legal last door
assignment in these two branches with the recorded order of
doors. It follows each single input, restoring all last doors after
47 questions. In B, 940 starts give 19 and 47 give 20. These are
counts of assignments. No probability over starts is used.

The sets of first 37 answers are disjoint. The following 36 answers
occur in both and extend to 0 in A and 1 in B.

```text
010101010010101001100101010010101010
```

Both starts extend to the rest of the tree by pointing 0 toward
33 and the other branches away from 0. This proves the worst-case
minimum for this binary detector on legal phases. The deposit need
not reach every phase. Extra information may shorten the test.

## What the answer predicts

On a separate copy grant at **7** instead. In 10,076 entrances the
two child rows together have 6,968 pairs. A predicts a 14 to 12
split and B predicts 13 to 13, with the same three column proportions
in either row. The [period proof](../LIMITS.md) gives the full
table and explains why the starting phases disappear. The detector
does not identify the names of the children in A. Matching the
labelled rows uses their recorded assignment.

All six tests use Level 2, the same two active sets and both
service traversals. For seed 1477 with ordinary priority the pair
counts were already known. Seed 1901 at both inlet priorities
checks new probes and serial continuations. Both shapes and their
predictions were known in advance. Every predicted count agreed.
The scope is a work survey and signed entry order. The detector
does not calibrate physical distances or the duration of a reply.

Run `python3 -IBS order.py` for the phase census, ticket checks and
paired comparisons. With the simulator installed run
`python3 -IB acquire.py` to compare the signed journals byte for byte.
