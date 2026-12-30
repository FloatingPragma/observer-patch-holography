# Which payments can the outside readers predict?

**With ten books closed, 35 neighbours gave one answer
for 120 of 132 future departures on six fresh openings.**
Every answer agreed with the hidden books. Twenty-four
answers correctly named a set smaller than all three
contacts. Twelve questions remained tied. On one of them
even every exterior payment book together left different
answers possible.

This is [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](HIDDEN_PLAN.md) ·
[Reader](hidden.py) · [Held openings](hidden.json.gz) ·
[Acquisition](hidden_run.py) · [One changed door](hidden_twin.py)

## 2a · A meeting unseen from outside

Take register 123608 and everything within two contacts.
Hide their ten books completely. This includes the station
where the two gaps [split](MOMENTS.md), the station where
they met and the outside reader of the [earlier response
test](REUNION.md). Only the 35 stations at three to five
contacts supply their payment books. Use two laboratory
endpoints, comparisons 76 and 80. Remove all later entries
and every division mark inside the prefixes.

The meeting on seed 86103 was already known. At the first
endpoint, 81 choices for the ten initial directions survive.
All give the same future sets of recipients in the test.
In particular, on comparison 77, 123598 pays only 123593.
It misses 123595 and 123597. On 78, 123597 pays 123608
and 129330.

At the second endpoint, 81 choices again survive. The next
responses are determined.

| Payer | Recipients at 81 |
| --- | --- |
| 123598 | 123593, 123595 |
| 123608 | 123587, 123615 |
| 129330 | 123597, 129335, 129341 |

Only 129330 pays the meeting station 123597. Its sole
payment at 82 goes to 123598. Thus both the split and
the meeting can be inferred while all three key observers'
own books are closed. The second answer uses an updated
outside prefix. It does not follow here from the first
prefix alone.

## 2b · Testing on fresh openings

Use the same panel and endpoints on ordinary openings
86107 through 86112. The laboratory supplies the common
endpoint number. [Matching contacts](ALIGN.md) recovers
the comparisons of every payment entering the third ring
from the fourth. The reader receives neither a seed nor
an initial direction from the interior.

For each endpoint ask which contacts each of the seven
even stations pays next. Then ask the same for the three
interior odd stations and finally for the centre. This
gives eleven sets of recipients. No later exterior input
can yet reach the tested payers. The first seven already
have their funding. The three receive only from those seven
and the centre receives only from those three.

| Determined sets | First six openings | Fresh six |
| --- | ---: | ---: |
| Next seven, out of 84 | 68 | 79 |
| Next three, out of 36 | 28 | 32 |
| Centre, out of 12 | 7 | 9 |
| Determined, out of 132 | 103 | 120 |
| Of those, fewer than three payees | 17 | 24 |
| Tied | 29 | 12 |
| Correct by always naming all three on all 132 | 102 | 100 |

The first six used seeds 86101 through 86106. The two
endpoints share much of their history. The tests within
each opening are correlated. The all-three comparison
answers every question, including ties. On the 120 cases
where the outside reader gave a unique answer in the fresh
group, always naming all three would have given 96 correct.

At the receiving end the three interior odd stations and
then the centre have no contacts missing from the forecast.
On fresh openings the outside readers predicted 42 of these
48 complete intake groups uniquely. All matched, ten of them
short. The other six were tied. A station can have a definite
intake even when one of its payers has two possible sets
of destinations.

### Why these predictions follow

Use stock four, ascending priority and the three cyclic
doors. At each station total available funding is three
plus cumulative receipts. Subtract earlier issues and use
at most three units. The earlier issue count rotates the
initial side. At the rim the first issue gives this side.
Inside, allow every combination of the ten initial choices.

For a sender that pays all three, the recipients are fixed
and the next side returns to its starting point. The order
within the triple cannot affect any receiver's order, which
uses the registered priority. An empty departure also leaves
the choice free. Branch into three choices when the first
partial payment needs the direction. Each unresolved choice
represents three possibilities. Check that the retained and
rejected counts sum to 59,049 for every opening and cut.

Compare every predicted rim issue and receipt with the
ordered word, including its length at the endpoint. Keep
all possibilities that agree. On every tested prefix the
survivors also agree on every outward contact at each
comparison, even where an external reader could have missed
a silence. The comparisons are within a region with no
source labels during the test. Keeping the outside opening
fixed, the same crossing payments therefore give the same
exterior payment books by induction. This establishes that
the different predictions in a tie are realizable when
the interior initial directions may vary independently.
A specified global random seed would be additional information.

Score after the forecasts. Check the original first issues,
each determined set, every individual contact at its receiver
and the full incoming groups where covered. The records come
from native settlements. The alternative initial directions
are a calculation under the law.

## 1 · A change nobody outside can see yet

On opening 86107 change only the initial direction of
123608 from side 1 to side 2. Repeat the native settlement.
Through comparison 76, **all 41,958 exterior working books**
match in the smaller region. All 43,390 match in the larger
one. The hidden responses have already diverged. On the
next comparison two exterior books differ, at 123595 and
123605.

| Payer at 77 | Original recipients | Changed recipients |
| --- | --- | --- |
| 123598 | 123593, 123597 | 123593, 123595 |
| 123610 | 123595, 123605, 123615 | 123595, 123615 |
| 129330 | 129335, 129341 | 123597, 129335, 129341 |

Thus waiting for another exterior payment can distinguish
two earlier histories. Equating agreement on the exterior
to a unique account of the interior would fail.

### Five extra reports

After both tests we asked for a fixed subset of the ten
interior stations, each reporting only its first paid side.
The five at 123597, 123608, 123612, 123615 and 129330 resolve
every forecast on all twelve openings. On the fresh six
alone one can omit 123612. These are retrospective results.

For each pair of surviving alternatives giving different
forecasts, list the stations assigned conflicting directions
in both alternatives. An unassigned side can be chosen to
match the other alternative. A sufficient panel has to
intersect every list. The checker finds a singleton list
for each of the required stations and verifies that together
they meet every list. This proves minimality among fixed
subsets supplying these first sides for every surviving
choice on these records. It leaves other possible readings
open.

A forecast of the contacts need not identify the directions.
At comparison 100 in each of the first six openings, 27 choices
survive and agree on every earlier set of recipients in the
interior. This separates recovery of a collective payment
pattern from recovery of each local order. The pattern alone
establishes no stable species, gauge charge, spin, proper
time or rest energy.

## Replay

Run `python -IBS hidden.py` here with Python 3.11 or later.
With NumPy and a C compiler, `python -IB hidden_run.py`
repeats the six held openings. `python -IB hidden_twin.py`
checks the changed opening and the original settlement
fingerprints. The [first six books](moments.json.gz) and
the fresh records use the same [locality check](MOMENTS.md)
on Level 202 regions about home 61797, radii 118 and 120.
The second traversal reverses independent work. The prefixes
transfer to matching local openings from Level 9 through
202. They cannot decide whether a wider excitation could
distinguish the level.

The uncompressed held archive has SHA-256
`3729495480e802e90fea542ca3e3c1d3bf28023b7a717175c5649a3c1fa30028`.
