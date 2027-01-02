# A witness sees the grant even when the timing stays put

**2a · OW-03 and OW-30.** On the [384 recorded copies](../README.md),
W's third neighbour V detects the extra unit in **256 of 256** funded
comparisons. At V's second intake after the cut, separated from the first
by two outgoing payments, S pays once. W pays alongside S only on the
funded arm. This gives zero false detections in 256 untouched and 256
opposite-arm readings. V is 65174 or 64130 on bounded Level 202 and
1942 or 2020 on complete Level 5, in arm order.

U's companion payment moved earlier in only **128** of those 256 cases.
Fix mounting, scan, appointment, arm and funding on that arm. V's entire
payment word from the original release through this intake is identical
across all 16 launches, including both timing outcomes on funded copies.
V alone cannot tell whether U's reading changed.

## Matching every outgoing ordinal

This is an exploratory check on existing records. Take the near and far
[circuits](../../README.md) in their recorded order as
`(A,D,R,_,_,_,E,D)` and `(U,C,X,_,_,H,B,C)`.
Subtract one from the last incoming group size at B and E before the cut
to get bits y and e respectively. W adjoins A and B. Its remaining
neighbour gives V. These inputs predict the following differences without
the launch labels or future clock readings.

| Services completed | y = 0 | y = 1 |
|---|---|---|
| 1 | B → C | B → H |
| 2 | B → C → U | B → H → R |
| 3 | B → W, C → U → C | B → W, H → R → D |
| 4 | B → W → V, U → C → X | B → W → V, R → D → R if e = 0, R → D → E if e = 1 |

Each row is cumulative. At all 52 workers the untouched list of issues
is a prefix of the funded one. Each arrow is one remaining issue after
matching those prefixes. The receiving pages agree and every contact
across the panel boundary has the same count in each service. All 52
workers issue during the four services in both copies. The extra issue
count grows by one each service. The unmatched door can change when the
untouched worker catches up.

Add one at B for the grant, then subtract each arrow at its tail and add
one at its head. After four services V always has one extra. Another
unit shifts from U to X in 128 cases, from R to E in 32, and nowhere
in 96. Only those last 96 have a single changed balance at that cut.
The shared B → W → V contribution alone cannot account for the timing
change. These are differences in payment counts, with no identity assigned
to individual units or elapsed time assigned to services.

Run `python3 -IBS read.py` here to recheck the [receipts](../responses.json.gz).
