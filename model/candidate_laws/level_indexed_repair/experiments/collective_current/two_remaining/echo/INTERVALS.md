# How much does fixed delivery cost the two clocks?

**2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
The final law remains open. On the [same endpoint records](../../../../openRSI/thermal/shells/TICK_SPREAD.md)
observers 19 and 40 compare the longest gap between their own receipts
with the shortest. Allow arbitrary waits and one observer needs a ratio
above 1.36. Suppose instead each receipt announces itself immediately
and all announcements in a given direction take the same positive time.
Then **at least one observer needs a ratio above 18 within a purchase
and above 22.83 across the block**. No change of time units affects a
local ratio. The numbers test delivery assumptions. The books contain
no measurement of the durations themselves.

[Exact check](intervals.py) · [Why fixed delays can fit](PROOF.md) · [Preparations](../../../../openRSI/thermal/shells/THREE_REPLIES.md)

## Read the same marks two ways

Use C, E and D, each priority separately, 104 purchases per block.
These are archived histories. Ignore news from before the start of
the comparison, giving it mark zero. For one purchase reset both
counts at its start. For the block reset only once. The initial local
counts before the block are 121 at 19 and 122 at 40.

Assign arbitrary increasing dates, translated into comparable units
by a stationary relative rate. Use only these two books at their
receipts. In the first comparison each reported credit must precede
the report. In the second, *every* credit that could have arrived by
that date must be included, with equality counted as arrival. Either
direction can have its own fixed delay. Allow different dates in
different preparations.

| Domain | Infimum of the larger local ratio with arbitrary waits | With fixed delivery |
|---|---:|---:|
| Each of 624 purchases | $\sqrt{1955/1056}$ | $18$ |
| Each of six blocks | $\sqrt{493/264}$ | $11+2\sqrt{35}$ |

The first column is the [precedence result](../../../../openRSI/thermal/shells/TICK_SPREAD.md).
Here are matching lower and upper bounds for the second.

## A long exchange inside one gap

Write A for 19, B for 40. Let $a,b$ be their minimum gaps in the chosen
units. For C use the receipt numbers below. For E subtract three from
every B index and for D subtract six. The A indices stay fixed. Continue
numbering into the second purchase when needed.

Read each line from left to right. Within a book, moving from 168 to
170 adds at least two gaps. At a switch of books use the mark. For
example, if B135 knows A164, B135's date is at least A164's date plus
the outward delay. B137 misses A165, so A165's date exceeds B137's
date minus the outward delay. At each switch first ask whether the
node on the right knows the one on the left. Otherwise use the left
node's missing report. The [reader](intervals.py) checks every switch.

These two paths recur in the comparisons.

```text
P   B136 A168 A170 B139 A174 A176 B142 A181 A182 B144 B145 A187 A191 B148 A194
Q   B149 A192 A193 B146 A186 B143 A180 B140 A171 A173 B137
```

Within one purchase use both chains below. A letter P or Q inserts
its entire line of receipts.

```text
A164 B135 P A198 Q A165
Q A165 A167 B134 A162 A164 B135 P B150
```

In each chain the two directional delays cancel separately. At least
one missed report makes the comparison strict. In each case the local
steps total 16 gaps at A and two at B. Thus A's gap from 164 to 165
and B's from 149 to 150 each exceed $16a+2b$. The station with the
smaller minimum therefore needs a ratio greater than 18.

Across a purchase boundary use the following chain S, first with the
three extra receipts on the last line, then alone.

```text
S   P A197 B151 A201 A203 B152 B154 A198 A200 Q

A164 B135 S A165
```

The extended chain gives A's gap above $19a+4b$. S alone gives B's
gap from 136 to 137 above $19a+3b$. Put $t=b/a$. The larger ratio
must exceed

$$\max(19+4t,3+19/t)\ \ge\ 11+2\sqrt{35}.$$

The minimum occurs at $t=(\sqrt{35}-4)/2$. The chains compare
inequalities between dates. Traversing one backwards in local index
across a switch is permitted by a missed announcement.

## Dates approaching the bounds

Temporarily allow equality on misses. Translate each B date by the
return delay. Only the round trip enters the [window constraints](PROOF.md).
The following integer choices give weak fits.

| Domain | A gap range | B gap range | Round trip | Period of repeated dates for C, E, D |
|---|---|---|---:|---|
| One purchase | 1 to 18 | 1 to 18 | 22 | No repetition required |
| Block, first fit | 1 to 23 | 1 to 22 | 27 | 824, 822, 823 |
| Block, second fit | 2 to 42 | 1 to 41 | 50 | 1516, 1514, 1518 |

For the block repeat a template by adding the period per purchase.
Each inequality on its entries asks that one date be at least another
plus an integer. Start at zero and raise each entry to meet its lower
bounds. The check expands the resulting template and verifies **every**
gap and report directly. The period is only a way to exhibit dates.

Divide the second block fit by two. Combine it with the first using
weights $2(1-t)$ and $2t-1$ respectively at the minimizing $t$.
All the weak inequalities persist. The minima are at least 1 and $t$
and the maxima at most $19+4t$ and $19+3t$. Finally add an arbitrarily
small positive multiple of a [strict fit](dates.py) to the dates and
delays together. The same perturbation works for a single purchase.
This proves sharpness without requiring periodic dates, a shared start
or a particular split of the round trip in the hypothesis.

## A check for an independent clock

Allow announcement delays to vary with ranges $d$ outward and $e$
on return. A known mark uses at least the minimum delay, even if a
later credit brought the news. A missing mark uses at most the maximum.
The extended S uses six positive and six negative contributions in
each direction. S alone uses five of each outward and six of each on
return. The two lower bounds can therefore lose at most $6(d+e)$ each.
If independent clocks cap both local ratios at $K$ on the block, then

$$6(d+e)>(11+2\sqrt{35}-K)\min(a,b).$$

This predicts a minimum variation in effective delivery when the cap
is low enough. A wait before sending can contribute to that variation.
A clock calibration, a measurement of travel time and any attribution
to geometry require further comparisons.
