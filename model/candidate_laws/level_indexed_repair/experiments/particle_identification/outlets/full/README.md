# Three collector payments on the whole Level 202 graph

**In a prepared whole-sphere experiment, the observer on triangle 184, lane 1, certified three payments to the physical collector at triangle 139, lane 1.** It received the first and fourth markers on the same door from triangle 136, lane 0. In the isolated-release arm the three terminal payments came from separate grants 2, 3 and 6. In the simultaneous arm the three exits had the same terminal ticket ordinals, and the 16 initially co-located units could be permuted without changing any reading. [Enrollment and assumptions](PLAN.md) · [Notebooks](books.json.gz) · [Readings](readings.json)

## Which physical outlet?

The bounded preparation in the [one-payment mapping control](readings.json) used compact station **228**, which corresponds to physical triangle **39**, lane 0. Its three physical neighbours are triangles 37, 38 and 36. The patch calls triangle 38 compact *home* 139 and therefore makes both its lanes collectors. On the whole graph the residue test applies to physical triangle numbers. Triangle 38 is a working home. No side of physical triangle 39 leads to a collector here. The difference in this case comes from compact numbering. The contact lies inside the archived patch.

A one-payment control settles one parked unit per working register, aims (39,0) at side 1, and admits one surplus there. The same native issue has side 1, ordinal 1 and payer credit 0 on both maps. On the bounded map it immediately increments the collector total. On the whole graph it increments **(38,1)'s own clock to 1**, writes incoming word 5 there, and leaves the collector total zero. This directly checks the physical effect of the remapping.

On the whole sphere, physical triangle 139 is an unprotected collector. Its lowest-numbered working neighbour is 136. The three doors at (136,0) lead to (900,1), (139,1) and (184,1), respectively. Choose the lower-numbered of the two working neighbours, (184,1), as the observer. Every table entry below uses physical triangle IDs. The JSON encodes a register as twice its triangle number plus its lane. [Whole and bounded collector conventions](../../../../RULE.md)

## Readings on two preparations

Give every working register on the whole sphere one parked unit. Make 136's first door point to the collector and the two neighbouring working receivers' hands point back to 136. All other hands initially point to side 0. Issue the ordinary working receipts in descending physical-sender priority. Protect the two reference observers and five source homes from the placement-one whole-sphere face and fractional draws. The source on each selected home begins on lane 0. The implementation uses integer arithmetic for the fractional face offset at Level 202 and reproduces the ordinary source draws on complete Levels 0–5. The selected hands, stocks and grants are supplied preparations.

| Observable | 16 units together | 16 units, one release through clearance at a time |
|---|---:|---:|
| 184's own receipt credits on markers 1 and 4 | 1, 5 | 1, 7 |
| Corresponding issue entries at 136 | 2, 13 | 2, 15 |
| Entries at 136 of the three hidden terminal issues | 6, 9, 12 | 6, 11, 14 |
| 136's receipt credits at those three issues | 2, 2, 2 | 2, 4, 4 |
| Eligible origins of the three exits | Permutable within the 16-unit cohort | Releases 2, 3 and 6 |

The outlet pays a different door on every issue in its fixed three-door cycle. Marker ordinals 1 and 4 force three complete turns between their issues and exactly three collector payments. The reader computes this before opening 136's book. Each separately cleared release carries the sole eligible excess. Matching the path from grant to terminal ticket identifies the respective payment counts as 5, 79 and 1. Each of the batch's 16 possible input names can be substituted for any other throughout its subsequent assignments without changing any issue or receipt.

Both preparations generated 1,737 payments and 16 terminal debits in all, ten of them from this outlet. All per-station word histograms agree. At 58 of the 346 visited working stations the order differs. At local entry 5, **credit 3**, observer 184 receives from 136 in the batch and from **187** in the isolated series. In the separate one-grant control the very first payment at 136 goes straight to the collector. Its working neighbours' journals stay empty, just as in the zero-grant control. The fourth marker is absent in both.

## How the whole-sphere execution was checked

The exact subdivision rule computes the physical triangle across any specified side without allocating \(20\,4^{202}\) triangles. Its ordered neighbours and reciprocal sides agree on all **81,900** sides of the official complete Levels 0–5. All **9,500** internal directed sides of the archived Level 202 patch have the same physical neighbour IDs. At each queried Level 202 side the code also checks the reciprocal direction. [Public screen refinement](../../../../screen.py) · [Independent address recursion](../../../../../../experiments/mamenas_visser_formation/reader.py)

With one parked unit and no funding, a register cannot issue. Starting with the actual grant, the sparse execution evaluates every eligible sender of each lane, then delivers the resulting receipts in native priority order. The excess at working registers plus actual terminal debits equals the admitted dose at each committed cut. An induction on the next paid contact shows why the unevaluated exterior stays quiet. Every issue uses its physical whole-sphere contact, including a collector outside the small-ID neighbourhood encountered along one longer path.

For the independent execution we took the finite set of touched stations, their immediate triangle neighbours and the protected homes. We renumbered the resulting 421 triangles, preserving lane, side, incoming priority and the original physical identity of each actual recipient. The public C kernel reproduced every compact signed word of every touched station through clearance in all four exposures. **For every C debit to its combined sink, the corresponding physical whole-graph recipient was independently verified to be an unprotected collector.** A debit to a missing working neighbour would fail the comparison. This makes the finite computation an exact experiment on this parked whole-sphere preparation. It does not transfer the bounded stock-four history to the rest of the sphere. An exit count still leaves particle identity, energy and parent–daughter relations open. [Acquisition, native comparison and finite-support check](run.py) · [Sealed reader](check.py)

With Python 3.11 or later, NumPy and a C11 compiler available as `cc`, run `python3 -I -B run.py` to repeat settlement, both executions and the topology checks, and `python3 -I -B check.py` to re-read the sealed counts and the 16 isolated routes. The compressed books have SHA-256 `7e2bda6579e93462fb2960a05003e583e0d06188539cf18f07567c0b5a27ec74`.
