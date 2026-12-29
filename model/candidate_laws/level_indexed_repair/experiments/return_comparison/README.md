# A local clock that two other stations can read

**On the complete Level 3 sphere, observer 2290 learns the difference
between three preparations on its sixth receipt.** Its report of
station 2279 reads 2, 5 or 4. Six receipts later the same observer
reads 8, 11 or 10. Another receiver three contacts from a different
station reads the same sequence two receipts later on its own clock.

The clock is a pattern of payments around six stations. It runs
without a further grant, imposed rhythm or written signal after
preparation. It can change the date a distant observer learns without
changing the observer's own payments. It supplies **no additional
stored work at clearance**. Its period in physical proper time is
open. These are experiments on [level-indexed repair v0.1](../../SPEC.md).
The final law remains open.

[Opening and predictions](PLAN.md) · [Derivation](MECHANISM.md) ·
[Clock transfer around the ring](listeners/README.md) ·
[Recover a date with its contact hidden](listeners/GAPS.md) ·
[Which optical flight did the observer time?](optical/README.md) ·
[Duration bounds from arrival order](optical/RESOLUTION.md) ·
[Search without aligned hands](SURVEY.md) · [Bilateral records](books.json.gz)

## 1 · What goes around the ring?

At the first orientation on Level 3 the ring in order is 2302, 2297,
2274, 2279, 2276 and 2301. Call these sites 0 through 5 and their
remaining neighbours P0 through P5. The latter are 2299, 2284, 2229,
2272, 2187 and 2290. The archive gives each physical address and its
compact register index for every preparation.

Give the even lane three units per working station and the odd lane
one. Align the initial doors on a regular region so that each station
ordinarily pays two neighbours and receives twice. For the forward
choice put one initial unit from 5 at 0 and advance the starting door
at 5 once. For backward put one from 2 at 1 and turn the starting
door at 1 back once. Supply no source labels. All eight choices,
including the combined change and each individual adjustment, use
ordinary service to settlement. The two names distinguish the order
of bursts. The disturbance travels round the ring in the same
direction in both cases.

## 2a · What the local observer measures

Count consecutive issues between receipts. On forward, a burst
of three issues is followed by one and then two. On backward the
order is three, two, one. The first three bursts gave the correct
phase and the next three followed the forecast at **90 of 108**
stations per choice. At site 4 on forward and site 0 on backward the
first emission had yet to register the change. Dropping that first
burst is a retrospective correction. After it all six agree. The
first three bursts are all twos on the blank.

A matching burst three positions later is due after six local
receipts including two from the outside neighbour. Compare every
successive start from burst two. The table gives the first failed
start at any of the six stations, indexing the original first burst
as zero. All earlier starts from index one passed. The two receiving
priorities and the two cycles give the same limits.

| Region and origin | Opening phase 0 | Phase 1 | Phase 2 |
| --- | ---: | ---: | ---: |
| Whole Level 3 at 2302 | 28 | 37 | 26 |
| Whole Level 4 at 912 | 46 | 53 | 55 |
| Bounded Level 202 at 1338 | 58 | 56 | 62 |

The [matched-ticket test](MATCH.md) follows the actual third payment
of a forward burst or the first of a backward one into the next
triple. It finds **56 to 129 consecutive linked triples** across the
prepared circuits. No isolated adjustment produced more than five
in either direction. A local repetition alone can easily mislead.

## 2b · What reaches other clocks?

**Two exterior clocks.** P3 and P0 retain the same first 80 compact
entries with or without the circuit. At each station close every
pair of receipts. For a starting date take the first remote close
reporting at least that date. Return the comparison the same way.
The [forecast](OUTSIDE.md) gave all 324 triples in the three primary
arms, including starts six and twelve receipts later.
[Peer reports](reports.json.gz)

| Direction | Blank | Either cycle |
| --- | --- | --- |
| P3 to P0 to P3 | 2 → 10 → 16 | 2 → 8 → 16 |
| P0 to P3 to P0 | 6 → 12 → 20 | 6 → 10 → 20 |

The middle reading advances by two receipts while the final reading
stays fixed. A round trip alone would miss this change. A threshold
report can confirm several earlier receipts at once.

**One clock inside and one outside.** The law exposes two native
readers at a time. Repeat the preparation with different pairs.
Every saved mechanical book for all twelve stations agrees across
placements through settlement. In all **432** enrolled readings
of the three primary arms the two [sign forecasts](SIGN.md) agree
with the actual reports. The [reader](read.py) also traces the
dates independently along the three specified contacts.
[Sign reports](sign.json.gz) · [Single listener test](JOINT.md) ·
[Encounter reports](joint.json.gz)

| Opening | 3 at P5 credit 6 | 4 at P0 credit 8 | 1 at P3 credits 4, 10, 16 |
| --- | ---: | ---: | --- |
| Blank | 2 | 2 | 0, 6, 12 |
| Forward | 5 | 5 | 3, 9, 15 |
| Backward | 4 | 4 | 2, 8, 14 |
| Both | 4 | 4 | 3, 8, 14 |
| Forward stock only | 5 | 2 | 3, 9, 15 |
| Forward hand only | 2 | 3 | 0, 7, 14 |
| Backward stock only | 4 | 4 | 2, 8, 14 |
| Backward hand only | 5 | 5 | 2, 7, 13 |

In the last column zero means no positive date yet. The four complete
choices separate at a single listener. Combining the changes brings
three receipts to site 1, which already carries an extra unit. It
can pay at most three times. The next missing payment absorbs the
difference. P3 first sees the forward date and then the backward
ones. All 216 predicted entries for those four choices agreed.
The partial controls show why the sign readings alone cannot identify
the preparation. The two exterior comparisons reject each individual
adjustment as an explanation of the complete pair of advances.

The counts here are finite comparisons on overlapping records.
The openings, instrument addresses and analysis are supplied.
Neither a physical second nor a change in gravitational potential
follows from these differences.

## What work could the observer recover?

Through settlement forward saves one issue from 5 to 0 and backward
adds one from 1 to 2. Those are the only differences in total
directed payments. The joint choice adds the two differences.
Holdings, next doors and collection agree at clearance across all
four choices. An additional common unit at 3 increases collection
by one in each case. The [legal payment argument](MECHANISM.md)
extends equality of the final work capacity to any common opening
grants within the rule's range. Dated tasks and the retained
histories can differ. The oscillation alone provides neither an
electron identity nor a measurement of its rest energy.

## Reproduce

Run in this directory. The first three readers use standard Python.
The acquisitions need the reference environment with NumPy and a C
compiler. They compare to the saved observations. Both traversals
were checked for the clock records.

```sh
python3 -IBS read.py
python3 -IBS match.py
python3 -IBS transfer.py
python3 -IB acquire.py
python3 -IB outside.py
python3 -IB sign.py
python3 -IB joint.py
python3 -IB survey.py
python3 -IB match.py --native
python3 -IB transfer.py --native
```
