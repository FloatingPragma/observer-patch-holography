# Which observer can tell how long the sender waited?

**The same first two payments to each listener were one return apart
in one preparation and two in another.** At 0, the sender, every entry
of the expanded journal through the second release agreed between
those preparations. Listener 3 could tell them apart. So could 5.
Giving either listener the existing second reader role let 0 read
the answer from one bit of a delivered credit.

These are complete Level 0 settlements of level-indexed repair v0.1.
The comparison identifies a local interval under [repeatability at a
contact](PROOF.md). The prediction of a separate counter below also
stands as a count without a time interpretation. Physical proper time,
the separation of handling and flight, and the final law remain open.

## 1 · What is timed

Match each payment by payer, recipient and ordinal on that directed
contact. At a station, consecutive receipts form an intake. Every
working station starts with at least one unit. Each intake therefore
causes an issue at the next opportunity. Follow a receipt to each of
the first three payments after its intake, stopping at the next intake.
Call one such step a passage. Earlier payments still count toward
contact ordinals.

An observer can compare two receipts from the same payer by walking
a chain of these steps. Count a forward step as +1 and a backward
step as −1. Half the sum gives the interval in returns. A backward
step compares entries after settlement. No packet goes back in time.
[The proof](PROOF.md) gives the calibration, including the missing
comparison through 24, and says when to refuse an answer.

## 2a · A different instrument at 5

On the [first test](PLAN.md) 0 issued to both 3 and 5 immediately after
the same intake. Only 0 identifies which two tickets belong together.
Compare the first such release with each later one. At 3 use only
the books of 3, 6, 9, 12, 15, 21 and 23. Make the prediction before
opening 5's book. During the first ten intakes at 5 count how often
16 paid it, excluding the starting intake and including the last.

In 64 openings, 16 has enough funding for at least ten complete turns
of its three doors. It pays 5 once per turn. Starting on the first
turn, that guarantees one reference payment in every one of 5's first
ten intakes. The two endpoints at 5 have the same payer 0. While
the reference is running, the number of intervening return units is
therefore the count on this second instrument. In the control the
extra thirty units go to 26.

| Openings | Pairs | Outside gate | No path at 3 inside gate | Tested | Wrong reference count |
|---|---:|---:|---:|---:|---:|
| Funded 16 | 658 | 408 | 12 | 238 | 0 |
| Funding moved | 520 | 312 | 4 | 204 | 170 |

The raw increment in 5's receipt credit differed from 3's answer in
every tested case in both arms. Counts share openings and starting
tickets. These are exact checks of records, with no sampling error
claim. Both instruments use the same local repair and service. The
calibration uses other settlements on the whole sphere.

## 2b · Changing the interval on purpose

In that first test, moving three units from 26 to 0 preserved both
endpoint ticket pairs in only six eligible comparisons. All six
durations stayed fixed. The [next test](RELEASE_PLAN.md) keeps the
tickets and changes the return traffic. Each listener reads the
first and second payments from 0. The first release pays 5, 3 and
11 together. Two spare units start at 34 or one apiece at 3 and 5.

| Spare units | 3's reading | 5's reference count | Second payments by 0 | Runs |
|---|---:|---:|---|---:|
| Both at 34 | 2 | 2 | Together | 8 |
| One at each listener | 1 | 1 | Together | 8 |
| One near and one at 34 | 2 | 1 | First to 5, later to 3 | 16 |

Why the changes? Each listener starts by paying 0. The extra unit
lets it also pay the next door. When 0 sends the first release,
the listener receives both that payment and its local reference.
With the head start the next two doors include 0. Without it both
doors lead elsewhere and a further intake is needed to pay 0.
With only one early reply 0 pays 5 first. Its next receipt funds
the second payment to 3. Comparing identical ticket numbers without
checking the issue groups would give a false clock disagreement.

## What 0 learns before the second release ends

The [reader comparison](STAMP_PLAN.md) repeats these preparations with
0 and 11 designated, then with 0 and 3, then 0 and 5. All compact
payment words on the sphere stay fixed when the reader choice changes.
Compare 0's expanded journal from version 0 through version 10.
In the paired releases this ends at the second issue to 3. With
reader 11, 0 receives
three times, pays three times, receives twice and pays twice. Across
all sixteen matched comparisons the whole prefix is identical for
one return and two. No function of that prefix can distinguish the
two durations. This exclusion concerns the [journal interface](../../../../../../engine.py)
at that cut. Later records and other interfaces can contain more.

With 3 or 5 designated instead, 0 receives that listener's credit
on each direct payment. In the paired trials the first mark is 1.
The second is 3 for one return and 5 for two. The bit “second mark at
least 4” suffices on this binary menu. It is already present in the
stamp. The change is which neighbour reports to 0. No new clock
field was added. Both reader choices agreed with both instruments
on 32 original and 32 fresh paired readings. The intervening issue
at 0 rejected all 32 split preparations under both choices by version
8. In 16 of them an extra receipt pushes the second issue to 3 past
version 10. The full compact book confirms the later issue.

These records distinguish different spacings of the emissions.
They give no evidence that motion between the same two contacts
slowed, that a source changed a metric, or that a clock travelling
with matter would agree. Even assuming reciprocal propagation and one
constant handling time per station, the [timing calculation](FLIGHT.md)
leaves 37 independent uncertainties in the flight times and gives 17
tests that cancel the handling terms.

## Replay

Run `python3 -IBS tickets.py`, `python3 -IBS release.py` and
`python3 -IBS stamps.py` here with Python 3.11 or later. These check
the [passages](tickets.json.gz), [release records](release.json.gz)
and [expanded journals](stamps.json.gz). For fresh native executions
with NumPy and a C11 compiler on Linux run `python3 -IB acquire.py`
and `python3 -IB ../acquire.py`. Each checks the opposite traversal
and the independent scalar implementation, then compares the archive.
