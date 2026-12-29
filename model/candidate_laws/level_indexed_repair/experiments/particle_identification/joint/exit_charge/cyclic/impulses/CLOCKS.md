# Which clock conversions survive a longer observation?

**On complete Level 1, three local entries and a phase fit 72 releases.
Five intervals exclude every such fit on the continuation.** This is a
comparison of the six [ring observers](README.md) under level-indexed
repair v0.1. The final law remains open.

## 2b · One flight already excludes steady rates

On release 68 of the bounded Level 202 series, match the two sides of
each payment in turn. Exactly one surplus moves. The numbers below give
the order of **receipts** on that path. They have no duration assigned.
The columns line up by the observer's own credit number.

| Observer | Credit 53 | 54 | 55 | 56 | 57 | 58 |
|---|---:|---:|---:|---:|---:|---:|
| A, 32670721 | 1 | 3 | 5 | 11 | 43 | |
| B, 33358336 | | | 2 | 12 | 40 | 42 |

In any strictly increasing comparison parameter, B's tick from 2 to 12
lasts longer than A's two ticks from 3 to 11 together. A's tick from
11 to 43 lasts longer than B's two ticks from 12 to 42 together.
Positive fixed periods would require both b > 2a and a > 2b. Even
allowing variable periods, the product of the two observers' respective
longest-to-shortest ratios exceeds four on this one flight.

This excludes a steady conversion to a common ordered parameter on this
flight. Moving clocks can accumulate different proper times along
different paths. The containment comparison alone places no such
requirement on two arbitrary proper times. See also the
[separate proper-time hypotheses](../../../../../paired_ticks/README.md)
for clocks assumed to maximize elapsed time between their endpoints.

## How much recent history does the fit use?

Consider only consecutive receipts at one station within one flight.
Let a proposed duration depend on the station and the last k compact
bytes up to and including the second receipt. Use all available bytes
if the book is shorter. Optionally add the first receipt's credit number
modulo three. The books continue across grants. A class with the same
inputs always receives the same duration. Allow different offsets
on each flight and require all receipts on it to have increasing dates.

| First 72 releases | Intervals | Shortest suffix alone | Shortest suffix with phase |
|---|---:|---:|---:|
| Level 202 collar | 172 | 9 bytes | 3 bytes |
| Whole Level 1 | 154 | 5 bytes | 3 bytes |

For the lower bounds, draw an arrow from each class to every class
strictly enclosed by it. A directed cycle requires one duration to
exceed itself. A cycle at k also excludes every shorter suffix in the
same family. For the upper bounds the [integer witnesses](dates.json)
assign positive gaps to successive endpoints on each flight. Sum the
gaps across each interval and verify equality within each class.
All omitted receipts can be placed in order within those positive gaps.
The [reader](timing.py) checks this with integers. SciPy is needed only
to search for alternative witnesses. The minima concern these two
specific families and this finite set of comparisons.

## Held comparison on the same working stations

Leave all books in place. Continue with twelve repeats of the six grants
specified in the [plan](CLOCK_PLAN.md). The resulting 144 flights
give 420 intervals. Here is a strict containment cycle for three bytes
and phase. A class is shown as station, starting phase, final three
bytes in hexadecimal. The positions in each row refer only to that
flight.

| Release | Outer class | Positions | Inner class | Positions |
|---:|---|---|---|---|
| 58 | 14, 1, 050203 | 1–13 | 9, 1, 040203 | 2–10 |
| 77 | 9, 1, 040203 | 32–48 | 0, 0, 040103 | 33–45 |
| 111 | 0, 0, 040103 | 30–40 | 7, 0, 030004 | 31–35 |
| 57 | 7, 0, 030004 | 2–16 | 13, 1, 030104 | 4–6 |
| 106 | 13, 1, 030104 | 48–56 | 14, 1, 050203 | 49–53 |

The last inner class is the first outer one. Even refitting every
duration cannot satisfy these observations. The same contact decoder
still recovers every local credit count on the new releases.

## What order can identify

When a fit exists, order by itself cannot select a ratio between two
distinct duration classes in this experiment. Change one positive
class duration by a sufficiently small amount. On each flight keep
each station's first receipt fixed and propagate the change through
its later receipts. Each receipt belongs to exactly one receiving
station. The updates therefore respect every duration equality.
There are finitely many strictly positive gaps, so a small enough
change preserves the full order. This changes the ratio to any other
unchanged class.

A new measurement must constrain rates independently. One test would
enrol a second periodic process, compare its returns at identified
contacts and predict its accumulated cycles under changed traffic.
The comparison would need to distinguish changes in transmission and
changes in the instrument itself. Merely increasing the suffix until
the order fits cannot supply that calibration.
