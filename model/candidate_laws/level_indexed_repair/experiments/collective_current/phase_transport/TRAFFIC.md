# Which readers can still tell that two signals were launched?

At the entrance to the [moving-pair experiment](MOVING.md),
65264 can still identify a double launch in all 432
openings. Further along, 65180 and 64128 can receive
**identical records** for a double launch and a single
one. Even the whole forward part of this panel can miss
the difference.

These are Level 202 windows of [level-indexed repair
v0.1](../../../SPEC.md). The final law remains open.
[Plan](TRAFFIC_PLAN.md) · [Native runs](traffic_run.py) ·
[Reader](traffic.py) · [One change](traffic.json.gz) ·
[Two changes](contacts.json.gz)

## 1 · Substrate

Change the first direction of one of the 18 registers
in the first three rings around 65180, either way.
Then try both ends of each of the 18 contacts between
these registers, with all four choices of turns. For
each background run blank, left, right and both on the
same six stripes. Keep the unrotated chart, ascending
priority and the original launch settings. Omit the
interventions that remove a branch.

The [preparation](probe_run.py) verifies empty source
masks throughout the chart of radius 25. In 18 transfers
only sources within radius 23 can reach the retained
radius five. Every retained source mask therefore stays
empty and no pair page arrives. The ordered issues and
receipts specify each retained book. This argument would
need a new check for labelled traffic.

## 2a · A payment at the entrance

The first closed group of receipts at 65264 includes
side 1 exactly for a double launch. This observation
came **after** examining the records. The rule has a
local proof. Chart positions below locate the contacts.

At 65271, position (−4,−1), the three possible payers
on sides 0, 1 and 2 are 65268, 65264 and 65266.
The first pays unless the left launch uses its unit.
The second always pays. The third starts with one
payment through side 0 and gains one payment per
launch, so it reaches side 2 only for both. Register
65271 starts on side 2, advanced to 0 by the left
launch. Spending all its receipts gives the table.

| Launch | Receipts at 65271 | Sides it pays in order |
| --- | --- | --- |
| Blank or right | 01 | 2, 0 |
| Left | 1 | 0 |
| Both | 12 | 0, 1 |

Side 1 pays 65264 at (−4,−2). Its other neighbour
65225 always receives on 0 and 1 from 65230 and 64176,
so it pays 1 and 2. That guarantees at least one receipt
at 65264 and a following issue closing the group. The
remaining payer can change the presence of side 0.
None of the 18 changes of direction can affect the
inputs to the table or the guaranteed receipt. This
proves the entrance reading for arbitrary first
directions in those three rings with the same stocks
and launch. The two sets of native runs check only the
specified one and two changes. The proof concerns the
first exchanges alone.

## 2b · What reaches the later readers?

Keep the [original groups and starting receipt numbers](MOVING.md).
Count a missing closed group, different starting number
or unrecognised group as unknown. Compare with the
ordinary prediction for each opening.

| Changes | Reader | Correct | Wrong | Unknown |
| --- | ---: | ---: | ---: | ---: |
| One | 65180 | 86 | 29 | 29 |
| One | 64128 | 59 | 66 | 19 |
| Two | 65180 | 117 | 43 | 128 |
| Two | 64128 | 91 | 129 | 68 |

Both readers gave every ordinary prediction on two of
36 backgrounds with one change and none of 72 with two.

Now ask only whether **both** were launched. Group the
complete ordered prefixes at both readers by exact
equality. Within a group a deterministic answer must
miss at least the smaller of the two label counts. The
table sums this minimum over groups, counting each
opening once. It also gives the number of openings in
groups containing both labels. The last comparison adds
every reader at chart coordinate x ≥ 0 in the retained
radius five, making 26 in all.

| Information | Tied out of 144 | Minimum errors | Tied out of 288 | Minimum errors |
| --- | ---: | ---: | ---: | ---: |
| Both returns | 76 | 12 | 136 | 27 |
| Both returns and changed settings | 41 | 12 | 89 | 26 |
| Forward panel and changed settings | 39 | 12 | 82 | 25 |

The retained endpoint is supplied for this comparison.
A shorter local report computed from these books cannot
resolve such a tie. Later receipts and outside stations
could. A failure to distinguish the two launches here
does not prove that the pair broke up.

### A second detector

After reading the 144 openings, combine the earlier
station 65169 with 65180. Use the [fixed group rule](TRAFFIC_PLAN.md#follow-up-after-the-first-144-openings).
It separated all 36 double launches from the other 108
while selecting the rule. In the 288 fresh openings it
recognised 71 of 72 doubles and rejected 208 of 216
other launches. It gave six false positives and left
one double and two other launches undecided.

All nine misses involved changing the contact between
65174 and 65169. The complete prefixes of 65169 and
65180 had no mixed group in either set separately.
This leaves room for a better detector. Identifying
the preparation upstream still leaves open whether
the same pattern persists downstream, and whether it
has a measurable charge, spin or rest energy.

## Reproduction

Run `python traffic.py` for the comparisons. In the
native environment run `python traffic_run.py` and
`python traffic_run.py --contacts`. Each opening uses
the [same windows](MOVING.md#reproduction) with work
order reversed on the larger one. Both settle and the
46 books agree through the first 18 transfers. These
are correlated tests of a prepared pattern. The
transfer count sets a retention limit for the lab.

The SHA-256 values of the uncompressed records are
`3b798dd0397335cc855fe106f0cc1b5473928ac2e1c5a2356c25bb91c4f97ca7`
for one change and
`902c886cb745b413e7cca4d460d8e420cd1eed05c9ce7111409e78739e8cb79b`
for two.
