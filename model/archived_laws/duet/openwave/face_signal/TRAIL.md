# Five face releases from one complementary pair

After the matched disappearance at 11 and 10, home 6 will take part
in the fifth release. No sign reaches 6. Replacing 10 by 16 gives the
same face 5 ledger immediately after strict and no subsequent face payment.
This is a conditional prediction on Duet L0. The end of preparation
in [trail.py](trail.py) precedes any clock marker.

## Matching and price

Start with blank seams, hands $e_4$, single loads except $1+s$ at 0
and $1-s$ at 10 or 16, for $s=\pm1$. Use $Q=6.5$ at 0, $3.5$ at
1, 2, 9, 18, 13, 12, 11 and 3 elsewhere. Match the seven transfers
$0\to1\to2\to9\to18\to13\to12\to11$ and the strict comparison to
the opposite sign, with tag 4 at every newly single home. Keep every
work answer. Both final settings work. The [receipt](trail.json) checks
the branch probabilities twice, by native answers and by two-hand
operators. All work answers on the matched branches leave the same rays.

For a specified eight offers, the match has probability 0.1160–0.1493
across settings. As the exact next eight free offers with those answers,
multiply by $(13/1200)^8$. This very rare event supplies a reproducible
preparation. After seven moves all homes are at the floor, all faces
stable. If freed there, the next load change is strict with probability
$2/3$ before imposing final tags. All upper hands have the same admission
at the floor and the two strict settings compete with one refund to 12.

Each of the seven moves stores one unit on the seams. Strict removes two load units,
adds one seam unit and leaves half a unit at each end. In both arms the
seam cost is now 8. In the 10 arm it falls to 3, paying five units. The
16 arm retains all 8. The trail supplies much of the outgoing energy.

## What listeners compare

The only enabled faces in succession are 3, 8, 1, 9, 5. Incoming
contrasts are $s(3,-3,-3,3,-3)$. The strict event and these releases
share successive pairs of witnesses (10,11), (13,14), (9,19), (5,19),
(5,15). Their local event orders establish the chain. Every participant
records its release. One positive branch pays 14, 19, 5, 15, 6 respectively
with no intervening reserve transfer. The free lottery can choose other
payees and can interleave transfers. A face 4 marker can disclose the arm.
Only the initial face 5 ledger is matched. This test establishes neither
a propagation speed nor a radiation species.

All later loads stay single. Every enabled face eventually releases
almost surely under free offers. Each approval probability is bounded
below by $\exp(-12/16)$ since the total excess is nine units. No refusal
or reserve transfer changes a seam. After $j$ releases the $2+2j$
spare halves can be routed arbitrarily on the connected graph with
positive probability before another release. There are
$\binom{21+2j}{19}$ such distributions with continued comparisons.
At first settlement the last face has just paid two halves to one of
its five members. Inclusion-exclusion leaves 79,676,235 distributions
in the 10 arm. The 16 arm settles immediately with one. Five rounds
of neighbour journal union deliver the records to all 20 homes.

## Why seven spare units are necessary

For **any** blank opening with one complementary pair, immediately
after strict the integer seams have one unit source and one sink at
the two original homes. If $\sum |e|\le7$, the directed flow splits
into a simple path and at most one simple cycle. All cycles that short
are pentagons. Enumerating every path of length at most seven and
adding either orientation of every pentagon to paths of length at most
two covers this class. The 10,500 entries include redundancies. Branching
over every allowed face leaves 720 words after four releases and none
after five.

Hence five releases require $\sum e^2\ge\sum |e|\ge8$. At cost 8
each edge has magnitude at most one, so strict could add at most
one seam unit. At least one of its two freed units must remain spare.
Cost 9 or more already requires seven opening units above the floor.
This bound allows prior releases, detours and transfers. The displayed
trail attains it.

## Settlement even on missed matches

Before strict the spare units plus seam cost equal seven. If either sign
has moved from its original home, the divergence at its current
home supplies an incident edge along which moving the sign reduces seam
cost. That move or an immediate strict is funded even at the floor.
Repeat until strict or the original loads return. With original loads
the circulation is blank or a single pentagon, which can release to blank.
Route the halves back to the opening and follow the trail, accepting
any tags. Thus every reachable integer configuration has a finite path
to strict. Finiteness and the uniform approval bound give almost sure
arrival. Subsequent releases strictly decrease seam cost. Only the
matched preparation guarantees the stated five releases.

Run this file's companion `trail.py` with the repository root on
`PYTHONPATH` and assertions enabled to recompute and check the receipt.
