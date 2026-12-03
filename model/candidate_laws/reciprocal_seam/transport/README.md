# Capacity of an observer's comparison

## Registered comparison

Use the electric release `20261203-electric-seams-v1` for each sphere and slice journal. The complete spheres and the
level 8 and 10 journals use seed 2026120113. Both level 202 prefixes use
seed 2026120202. Each owner starts
with its own addressed material reading. The native journal records the first
version at which another reading is acquired, its load and its receiver-local
ingress. The scientific question is how many separately addressed entries a
directed gateway must be able to deliver in one comparison to reproduce
those records. The unit is an immutable origin entry, the time unit is a
synchronous comparison, and the two directions of a gateway are independent.
Each alternative uses the same enrollment, initial loads and receiver.
Preloaded remote records, within-version relays and packing several origins
in a packet are outside the comparison.

Use every ordered receiver/origin pair on the four complete spheres in the
[release manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/catalogue.json).
Keep self records and unreachable pairs. For each receiver and version compute
the largest batch at one recorded ingress. Repeat allowing any predecessor
that possessed the origin one comparison earlier, using the exact three-slot
matching bound. One required batch larger than one excludes one entry per
directed gateway per version on the corresponding observable. Report totals,
maxima and an addressed witness. Reject results if the previous-version
source, earliest arrival, load, or native tie rule disagrees with the archive.

On the complete level 8 and 10 observer-zero journals and both published
level 202 central prefixes, measure only the fixed-ingress batch demand.
The prefixes describe the same preparation and count separately. A single
receiver's demand lower-bounds the federation requirement. A selected journal
does not identify alternative predecessor slots. The level 15 buffered sample
is outside this comparison.

On levels 1 and 2 run a bounded local alternative to quiescence. Each owner
broadcasts its oldest pending entry once per comparison to its enrolled
neighbors. Break simultaneous queue insertions by origin address and
simultaneous arrivals by receiver-local slot. Compare every first reading,
its ingress, version, load and eventual presence. Keep comparisons in which
nothing arrives. A missing reachable reading, a spurious reading, a changed
load or a faster arrival falsifies the proposed eventual-consensus or
causality result. Delays and changed ingresses distinguish the two laws.

The public release reports tests of reachability and first-arrival distance.
The batch comparison uses those published data as a retrospective audit.
The [v3 consensus theorem](../experiments/causal_order/VERSIONED_REPAIR.md)
protects first arrivals, supplier versions, ingress and closure.
Its proof uses access to all neighbors' previous versions at a local
comparison. The bounded alternatives below protect the eventual home
readings under their own rules. A logical version can be shared across
independently dispatched comparisons. It assigns no duration in seconds.
The capacity bound measures packet resources under the specified encoding. Independent
source entropy, a conversion to an observer's material clock, and a physical
propagation speed each require a separate measurement.

## What the observers recorded

The complete journals contain 27,961,600 ordered receiver/origin pairs,
including 78,640 absences. At level 4, receiver 2165 acquired 106 remote
readings in version 51. Slot 2 was the only timely ingress for each reading.
A one-entry gateway fails even if the simulator chooses all
routes in advance and may change which ingress the receiver records.

| Complete sphere | Receivers | Minimum capacity for recorded ingresses | Minimum allowing rerouting | Receiver and version witnessing the latter |
| --- | ---: | ---: | ---: | --- |
| 1 | 80 | 13 | 13 | 19 at 8, slot 0 |
| 2 | 320 | 28 | 28 | 308 at 15, slot 2 |
| 3 | 1,280 | 56 | 56 | 210 at 30, slot 1 |
| 4 | 5,120 | 106 | 106 | 2165 at 51, slot 2 |

For a selected receiver we can count its arrivals by version and gateway.
Even without the recorded ingresses, a shell of $b$ distinct arrivals
requires at least `ceil(b/d)` packets on one of its $d$ enrolled gateways.
This additional counting bound uses the same archived readings. The complete
set of admissible predecessors is available only on the four complete spheres.

| Selected journal | Peak entries on one recorded ingress | Largest shell across three ingresses | Lower bound with rerouting |
| --- | ---: | ---: | ---: |
| Level 8, owner 0, sealed at 1,536 | 855 | 1,372 | 458 |
| Level 10, owner 0, sealed at 6,144 | 3,132 | 5,419 | 1,807 |
| Level 202, central prefix through 2,582 | 4,995 | 7,538 | 2,513 |
| Same owner and preparation through 3,000 | 5,824 | 8,800 | 2,934 |

### Proof of the minimum

Verify the version-zero home reading from the local material record. For every
other origin the earliest finite version must be one plus the least version
in any enrolled neighbor's journal. A reading is absent exactly when it is
absent at every enrolled neighbor. Finite times decrease to the origin, and
the recurrence propagates every reachable reading. The lowest offering slot
gives the native ingress. These checks cover all receiver/origin pairs.

For one receiver and one version, let each arriving origin have a set of
eligible slots. A supplier must have held the reading at the preceding cut.
An earlier supply would contradict the verified earliest-arrival recurrence.
For each nonempty slot set $S$, count the $c(S)$ origins whose eligible
slots are all in $S$. Capacity $k$ requires $c(S) \le k|S|$.
Conversely, replace each of the three slots by $k$ copies. For any group of
origins the union of their eligible slots contains enough copies by the
inequality for that union. Hall's marriage theorem supplies an assignment.
The largest `ceil(c(S)/|S|)` over all seven sets, receivers and versions is
therefore sufficient. Induction over versions realizes every transmission
from an acquired reading. With prescribed ingress each origin has just one
eligible slot. Duplicate offers can be suppressed in both constructions.

On levels 1 and 2 an offline scheduler executes both optimal assignments,
reading the load from the supplier's memory, and fails one unit below each
minimum. A cube control distinguishes the two observables: lowest-slot
ingresses require capacity two, while rerouting realizes the times at one.
The scheduler has the target timetable. The local alternative below only
has its queue and the entries offered by its neighbors.

### What a bounded local law preserves

Each owner forwards an entry once. On a finite connected component each
queue therefore has finitely many insertions, and any inserted entry is
eventually broadcast. Induction on path length delivers each home reading
to every reachable owner with the original load. Each transmission crosses
at most one enrolled gateway in a comparison. Capacity limits can delay
first arrivals. The component drain and one quiet comparison define an
offline end of observation; the local rule runs without that signal.

| FIFO result | Level 1 | Level 2 |
| --- | ---: | ---: |
| Reachable readings including self | 6,400 | 100,498 |
| Delayed first readings | 5,980 | 98,854 |
| Maximum delay in comparisons | 69 | 298 |
| Readings with different ingress | 671 | 14,765 |
| Jointly absent pairs | 0 | 1,902 |
| Earlier, omitted, spurious or altered loads | 0 | 0 |

A reader that stops at its first empty comparison would miss 5,365
subsequent readings on level 1 and 96,479 on level 2, with the other
observers continuing to forward. At level 1, owner 0 is quiet in version 2
and receives owner 1's load 2 through slot 1 in version 3. Native v3
delivers that reading in version 2. Thus preserved eventual consensus
permits distinct arrival times and distinct local stopping rules.

The exclusion applies to uncompressed addressed-entry transport with
independently budgeted directed gateways. The v3 snapshot rule admits
batched comparisons. A bit budget requires a payload and source-information
model. A physical speed or distance requires an independent clock and
ranging instrument on the same histories.

## Local completion by disclosure of enrolled gateways

The FIFO first-arrival comparison exposes empty local cuts followed by fresh
readings. This follow-up tests a distinct transport service on the identical
level 1 and 2 material preparations. Each owner issues four indivisible
reports, its home load and one neighbor address or closed mark per native
slot. A sender broadcasts its oldest report once, at most one per directed
gateway and comparison. Same-cut insertions use origin order then report
index (load, slot zero, slot one, slot two). An owner's initial reports use
that same order. Waiting for new entries consumes local comparisons.

A receiver initially knows its own four reports. It adds every reported
origin and every named neighbor to its obligations. At the first cut at
which it has all four reports for every obligated owner it seals the
reader. The sender drains its queue after local seal. The comparison uses
no preloaded component size or roster, global quiet flag, timeout or remote
queue inspection. The local neighbor reports are faithful, fixed for the
run, and internally attributed to their origin. Authentication against
a dishonest neighbor requires another protocol.

The gate covers every observer on both spheres. Separate fixtures exercise
isolated observers and the omission of a closed mark. At its
own seal the reader must have exactly the reachable origins and their original
loads and agree with every neighbor report. After sealing it must never
discover another entry. A missing disclosure must prevent closure if the
reader has an outstanding obligation. Run a control withholding one declared
slot report globally from the lexicographically least owner with an enrolled
gateway on each sphere. Suppress the slot-zero report at issuance, including
in the issuer's book. Its gateway continues to forward ordinary traffic.
Retain the nonsealing receipts. The measurement cut
for this control is drained queues. Report local seal cuts, emission counts
and traffic on directed gateways, including the cost and width of address
disclosures. This transport changes the packet contents and queue order.

At seal the obligated set contains the receiver. Every member has disclosed
all three gateway endpoints or closed marks, and every endpoint is also a
member. A proper subset of a connected component containing the receiver
would have an edge leading out. The obligated set therefore contains its
entire component. Every received origin lies in that component by local
forwarding. All four faithful reports of each member have arrived. Conversely,
finite FIFO delivery brings every issued report to every member, so each
reader eventually seals when all reports are issued. If one report is suppressed, a seal
anywhere in its component would imply possession of that missing report,
which is impossible.

Each row gives one complete simulated run. The bounds on seal cuts refer to
the first and last receivers to certify their books. No reader acquired a
fresh report after its own seal in any of the four runs. The receipt gives
every owner's seal cut in native address order, with −1 for an owner that
had not sealed at queue drain. [Transport receipt](capacity.json)

| Native sphere | Disclosure arm | Readers sealed | First and last seal cuts | Broadcasts after sender seal | Directed packets |
| --- | --- | ---: | --- | ---: | ---: |
| Level 1 | Complete | 80 of 80 | 297–322 | 587 | 67,200 |
| Level 1 | Slot withheld | 0 of 80 | none | 0 | 66,990 |
| Level 2 | Complete | 320 of 320 | 4–1,271 | 1,794 | 1,037,272 |
| Level 2 | Slot withheld | 3 of 320 | 4–12 | 10 | 1,036,454 |

In the unaffected level 2 component, readers 115, 113 and 112 sealed at
comparisons 4, 11 and 12 respectively. Positive completion is locally observable. Interpreting a
nonseal as a missing report here uses the external queue-drain check.
With a known upper bound $N$ on the component size, the same synchronous
service also gives a conservative deadline. At most $4N^2$ broadcasts
can occur in the component, and every comparison before drain includes
at least one broadcast. Thus an obligation pending after $4N^2$ comparisons
cannot be waiting on an issued report under reliable, work-conserving delivery.
The implemented local reader uses only the disclosures.

For a component of $m>1$ owners with $e$ undirected links and $p$ distinct
issued reports, the transport makes $mp$ broadcasts and $2ep$ directed
transmissions. Here $p=4m$, or $4m-1$ with one report withheld. An isolate
transmits nothing. Each packet identifies an origin, a two-bit report kind
and a fixed-width value large enough for an address or closed mark and for
the three possible loads. On the two spheres this encoding uses 16 and 20
bits per directed packet, totaling 1,075,200 and 20,745,440 bits in the full
arms. This counts the payload and header under this encoding. Local storage,
link framing and energy require their own units. Each reader holds at most
four reports per reachable owner.

## Replay

The [source pins and decoder](archives.py) bind the native material rows,
the complete journals and the selected-journal metadata. The level 1 NPZ
is the 9,295-byte published archive. Its offline replay also exercises
constrained routing, FIFO transport, quiet comparisons and the receipt check.
Install `model/requirements.txt` and run from the repository root.

```sh
python -OB -m model.candidate_laws.reciprocal_seam.transport.replay --check
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/transport
```

For the [complete receipt](capacity.json), the full offline replay reads
the twelve pinned objects from the [native run directory](../runs/README.md).
The small-sphere [journal producer](../runs/scheduled.cpp) has SHA-256
`86e4d91159eb0f332b6c3e400acb85fbc04234b05128fa7ff766193c8aeb0835`.
On the four complete spheres, the replay checks every first arrival against
the previous-version rule. On the four selected journals it verifies the
pinned files, decodes the recorded ingresses and versions and checks their
censuses and seal or prefix boundary. [Publisher's producer and archive manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/catalogue.json)

```sh
python -OB -m model.candidate_laws.reciprocal_seam.transport.replay --full --check
```
