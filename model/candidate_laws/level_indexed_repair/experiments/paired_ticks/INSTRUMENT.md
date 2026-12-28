# Testing an extra report before the return

**Level-indexed repair v0.1 · 2a and 2b.** The [ordinary forecast](README.md)
misses two grants. A proposed one-bit report resolves those two cases.
It also fails on a new bank. The flag and the return witness below
are passive instruments. The original packets carry neither extra
field. The final law remains open.

## What was fixed

Use the whole Level 1 bank and the clock placement at 98 and 105.
Give a preliminary grant at each possible address in turn and clear
it. In a second series grant twice at the same address, clearing each
time. Keep all existing books. Require the last payments of 98 and
105 to be on door 2 as in the original calibration. Take that cut
as the agreed opening. Try a separate single grant at each working
address. The two readers share the opening credit at 105.

At 105 set a flag on a payment if more units have been issued since
opening than have arrived from its door-0 neighbour 68. On this single
flight it suffices to remember whether the previous arrival came from
68. The first debit without such a return sets the flag permanently
for the flight. Carry it on each subsequent transfer.

Stop reading at 98 when the first three new entries are `fc f8 fd`.
Forecast the report on its next receipt relative to the 105 opening
credit. A missing return counts as a miss.

* A uses the incoming mark. Predict 3 for a report below 2 and 2 otherwise.
* B uses the new flag. Predict 2 if set and 3 otherwise.

| Seed | Earlier grants | Matched banks | Admitted cases | A correct | B correct |
|---|---:|---:|---:|---:|---:|
| 1477 | 1 | 55 | 1,261 | 1,171 | 1,261 |
| 1477 | 2 | 52 | 1,476 | 1,405 | 1,476 |
| 1479 | 1 | 3 | 4 | 3 | 3 |

Seeds 1478, 1480, 1481 and 1482 gave no matched openings. Seeds 1483
and 1484 gave ten and two matched openings respectively, with no
qualifying prefixes. None count as successes. After seed 1478 gave no
matches, the search extended through 1484. The counts describe a
finite menu with shared preparations and highly selective admission.

## The same proposed inputs, different answers

The [reader](instruments.py) processes the prefix of each new native
run. The two examples below also stop the C service at that cut and
freeze the answer before continuing. The scalar implementation checks
the cold opening independently.

| Seed, preliminary address, next address | Current relative report | Flag | Next relative report | Return |
|---|---:|---|---:|---|
| 1477, 1, 37 | 2 | set | 2 | 98 → 103 → 98 |
| 1479, 109, 110 | 2 | set | 3 | 98 → 103 → 96 → 35 → … → 105 → … → 98 |

The relative reading and flag alone cannot determine the next mark
across banks. Absolute credits, earlier histories and other records
can differ.

## What one previous payment certifies

Try a separate bit indicating whether 103 has already paid on this
flight and last used door 2. Carry it with the unit and update it
only at 103. After the qualifying prefix, 98 will pay 103. If the
bit is set, 103 must next pay back on door 0. The only active unit
has already carried away 103's prior report. On its return the old
report at 103 cannot increase the maximum. Thus the foreign mark at
98 stays the same on that echo.

The condition certifies 367 of the 1,261 returns and 349 of the
1,476 returns, all correctly. It declines all four on seed 1479.
No conclusion about the duration of a detour follows from this
direct echo.
