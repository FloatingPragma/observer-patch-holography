# A response to two inputs together

On a complete Level 6 sphere, observer 5479 heard two
replies when two incoming payments failed together.
Either failure alone gave three replies, just like the
control. Observer 5472 repeated this distinction when
5479 had no spare. With the ordinary three spares, 5479
absorbed the loss and 5472 heard three replies in all
tested cases.

These are readings of [level-indexed repair v0.1](../../../../SPEC.md).
A local account of the jobs explains the entire effect.
The final law, particle identity and rest mass remain open.

## 2a · Observer measurements

The [six-door prediction](HEX_PLAN.md) starts at a
collector built into the law. Each arrow into the
junction below follows a payment that can go missing.
The two inputs need no new grant.

```text
                  5484 → 5497
                 /           ↘
collector home 2709           5474 → 5479 → 5472
                 \           ↗
                  5434 → 5429
```

Read 5474 after its 30th receipt and a full set of
three purchases. Read 5479 and 5472 after their own
33rd receipts and three purchases. Count incoming
payments until the next actual issue in each book.
These are three local appointments. The observers
require no common clock.

The first four runs turn the first door at 5484
and 5434 independently. A turn delays a missing
payment. The last run gives 5479 its ordinary opening
stock. The two other stations always start with four.
Seed 92181 supplies all directions outside the six
specified in the plan.

| Missing at 5474 | Replies at 5474 | Initial units at 5479 | Replies at 5479 | Replies at 5472 |
| --- | ---: | ---: | ---: | ---: |
| Neither | 3 | 1 | 3 | 3 |
| Only 5497 | 2 | 1 | 3 | 3 |
| Only 5429 | 2 | 1 | 3 | 3 |
| Both | 1 | 1 | 2 | 2 |
| Both | 1 | 4 | 2 | 3 |

At 5479 the deficit relative to three replies is
one for the two inputs together and zero for either
alone. Its mixed difference is exactly one. This
rules out a sum of independent single-input deficits
at this appointment. At 5472, with no spare at 5479,
the same mixed difference is one.

In a second neighbourhood, seed 92182, registers 6921
and 2801 both missed 2704. Receivers 2711 and 2708
read two and two, then two and three on restoring
the spares. We tested the two stocks there. The
single-input controls in the table are from the
first neighbourhood.

We also [selected an ordinary opening](ORDINARY_PLAN.md)
by its first directions alone. Seed 100354 was the first
match starting at 100000. All 81,920 homes kept their
ordinary settings. The 701,162,982-entry settlement
gave the last line of the table. Selecting this opening
establishes occurrence, with no frequency estimate.

## 2b · Shared events

At each junction we match the three paid offers to
the recipients by payer, door, ordinal and carried
marks. We check the recipients' answering jobs and
every positive return. Even when both inputs fail,
5479 pays 5474. That receipt and 5474's next issue
close the response. The full groups of purchases
made by 5479 and 5472 are themselves dated by the
preceding offers. Their own later receipts and issues
close their readings.

The earlier local books of the three observers at the
first hexagon agree byte for byte across all five trials
at seed 92181 up to the appointments. Both orders of
independent work gave identical selected records and
full history digests within each trial, including the
[ordinary opening](ordinary.py). These comparisons use
the original payments, including their marks. The
prediction uses only the counts and payer identities.

## 1 · Substrate

Each working neighbour of the collector loses one
incoming job per return while its two other neighbours
continue to pay. Its omissions cycle backwards around
its doors. On each aligned arm the intermediate observer
lacks that payment on the first, fourth, seventh and
tenth returns after its first offers. It spends three
spares on the first three misses. At the fourth it
buys only two jobs. We matched all ten groups on each
arm. Turning the first door of the payer by one delays
the first miss and leaves only three by that appointment.

The junction has already spent down to one retained
unit. Its next jobs pay 5497, then 5479, then 5429,
as far as it can afford. With one incoming payment
it misses 5479. With two or three it pays 5479.
This explains the joint reading. Whenever 5479
has a spare it can still buy all three jobs. Otherwise
it omits the job at 5472.

Changing just the junction's first door gives a further
control. Start on 2 and **either** missing payment is
enough to deprive 5479. Start on 1 and 5479 is paid
first in every case. The same choice at the junction
therefore changes what the far detector can infer
about the two inputs.

### What follows at Level 202

The [integer check](hexagon.py) uses the [bounds on
omissions](PACKING.md) to cover arbitrary payments
across the boundary of the first 4096 homes. For each
of the two hexagons it varies the five first doors on
the arms and at the junction, both stocks at the near
reader and all three first doors at the far reader.
The first door at the near reader is fixed as specified
in the plan. All other first doors are free.

We require the per-contact bounds to meet through
each of the three appointments and the answering
group. Asking for an extra group can leave the bounds
apart. The stopping rule uses only the three offers
and the actual response. All $2\times3^5\times2\times3=2916$
settings give the predicted reading, 1350 with three
and three per hexagon, 54 with two and two, and
54 with two and three. These are counts of cases in
a finite calculation. The native measurements above
come from complete Level 6 spheres.

The same internal contacts and placement-one
collectors apply from Level 6 through 202. On stock
four, six specified first directions suffice for the
joint signal at the first hexagon. In the disjoint
[blocks](PACKING.md) with the same collector addresses,
independent uniform starting doors would give that
particular pattern probability $3^{-6}$ per block.
After excluding protected blocks, the expected number
of such patterns at Level 202 under this assumption
exceeds $10^{114}$. This lower bound concerns a local
response to ordinary traffic. It says nothing about
the abundance of any particle.

### Why the first locations failed

We first selected two [junctions in a cut](JOINT_PLAN.md).
Every one of 324 combinations agreed on that cut.
For both locations the nearest absorbing edge is six
contacts away. The exterior bounds failed to enclose
the full comparison on all 81 openings per location
checked at ordinary priority.

On a complete Level 6 sphere with the same local doors
and seed 92180 elsewhere, both input stations bought
three jobs in place of the two seen on the cut. In
all five trials the junction and both readers got
three replies. Four of the five joint forecasts failed.
We keep the [original trials](joint.py) separately.
The [matched cut](EDGE_PLAN.md) isolates the edge.
We copied all 4096 inner homes from each complete run,
including the first doors, stocks and initial marks.
Only outside contacts now absorbed payments. Both inputs
returned to two jobs in all five cases, restoring all
five earlier cut forecasts. In the case with both
inputs missing and no spare the three reply counts
changed from three, three, three to one, two, two.
An artificial edge can supply the entire joint effect.
The replacement test starts from real collectors and
checks the outside bounds again.

Run `python joint.py --read`, `python hexagon.py --read`
`python edge.py --read` and `python ordinary.py --read`
with assertions enabled.
Omit `--read` to repeat each native settlement in both
work orders. The [tests](../../../../test_paid_returns.py)
pin each archive by the SHA-256 of its uncompressed
records and preserve the failed forecasts.
