# What can observer 31 tell from one receipt?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202, seed 1477.**
At its credit **105**, observer 31 can recover an earlier reading
from observer 12. In all 72 eligible continuations the report from
25 minus 111 gives the price 12 paid to weigh the surplus. Each time
31 passes both registered readings on to 46 at 46's credit 90.

That agreement survives changing the purchaser. A prediction for
which of two later receipts comes first does much worse. On the last
18 calls, matching the sender's issue date and an extra entry signal
still gets only **9 right**. A further detector distinguishes the
outcomes on this whole finite panel. We chose it after seeing the
misses.

## From a price to a shared reading

Use the [closed balance at 25](../README.md) with its two reference
prices fixed. The earlier price at 12 is two when the moving unit
is kept or replaced, three when withdrawn. Register 0 and 25 from
the opening in place of the [earlier pair](STAMPS.md). Read the two
counters at 31 on its first receipt after a new buyer admits one
ordinary unit. The monitor stores the resulting local readings.
Neither reporter needs a direct contact with 31.

The census includes every buyer with a nonempty earlier payment
word on all three preparations. In 310 of 504 continuations, 31
receives nothing. In 122 the first payment comes through another
door. The other **72**, from 24 buyers on three preparations each,
come from 14. Every one has one of the four predeclared pairs.
The two columns refer to different observers' receipt counts.

| Latest from 0 | Latest from 25 | Price predicted at 12 | Original prediction |
|---:|---:|---:|---|
| 157 | 113 | 2 | 46 first |
| 156 | 113 | 2 | 14 first |
| 157 | 114 | 3 | Neither |
| 156 | 114 | 3 | 14 alone |

The two targets are 46 at 92 and 14 at 161, their third and fourth
new receipts respectively. “First” requires both, and “alone” means
only that target occurs by the end of the probe. The call precedes
every target that occurs. The very next payment reaches 46 in every
case. In 69 calls the issue from 14 was at 159, just after its second
receipt. In the other three, 14 bought the unit and issued at 158.
This distinction survives every change of units preserving the
matched local events.

## What transferred to new buyers?

Each row adds fresh buyers. Distance here counts contacts only.
The two service orders repeat each result. Replacement reproduces
retention. The counts describe this finite menu.

| Panel | Releases | Calls | Original table right | New test fixed before this panel |
|---|---:|---:|---:|---|
| 7 and 52, used for design | 6 | 6 | 6 | Check the new registration |
| [One or two contacts away](TRANSFER_PLAN.md) | 42 | 30 | 19 | Earlier price right on 30 |
| [Third contact layer](THIRD_PLAN.md) | 39 | 18 | 7 | Each of three revisions right on 15 |
| [Remaining paid buyers](CENSUS_PLAN.md) | 417 | 18 | 1 | Entry and date right on 9 |

The first misses included buyers 9 and 79. A bit marking low buyer
credit, a report pair from 18 and 35 combined with the price from
12, and an entry flag all separated the outcomes so far. The
first alternative pools a launch reading. The second reconstructs
the two columns from the paid books. The third can be read locally.
Set a question bit at purchase. If 7, 18, 35 or 52 **first** learns
of it through 0, 9, 56 or 79 respectively, set the shared entry
flag. Predict neither when flagged. The new (18,35) reports on the
third panel included (60,42). All three revisions missed exactly
the three purchases at 14. Its second receipt now follows 31's
call, so it cannot identify the earlier issue.

Require an issue at 159 on the last panel. All 18 calls qualify.
Buyers 50 and 73 give 46 first, and 104 gives 46 alone, on all
three preparations. Each produces the same reports (156,113) and
unflagged date at 31 as 48 on retention. On that purchase 14
comes first. Even the same local price, entry flag, immediate
handoff and issue date leave incompatible later predictions.

## How much additional information suffices here?

With **only fixed latest-credit columns** at 31's first receipt
from 14, three columns are necessary and sufficient on the first
36 calls. Four are necessary and sufficient on all 72. For every
pair of unlike outcomes the [reader](transfer.py) lists the
reporters whose delivered counts differ. A successful fixed set
must meet every such list. Branching on one remaining list until
all are met gives seven minimum triples on the first sample and
eight minimum quadruples on the full sample, including 18, 25, 35,
137. The complete reconstructed vectors never agree on unlike
outcomes. This is a result for passive reconstruction. The regular
instrument retains only two registered counters.

A different apparatus uses the two live counters and the
[paid question method](../../../../../../../../../../../../../../../../../../../../../cut_variance/source_telemetry/measure.py).
In addition to the question and entry bits, 14 marks a first
send to 31 at credit 159. Observer 137 marks its first and
second receipts of the question. These five bits travel in
the existing payment labels. At credit 105, 31 can use the
following retrospective rule in order.

1. Two visits to 137 give 46 alone. One gives 46 first.
2. Otherwise the entry flag gives neither.
3. Without the date mark, price two gives 46 first and price
   three gives neither.
4. In the remaining cases use the original two counters.

It reads all **72 of 72** eligible cases on a single copy each.
No outcome is written into a packet. The sensors and decoding
table were selected on these cases. No result assigns a duration
to a flight, infers a mass from the price, or makes the price
a gravitational acceleration. A new source opening with the
same clock correspondences would test the transfer.

## Replay

Run **python3 -IBS transfer.py**. It checks the [opening](past.json.gz),
[initial](transfer.json.gz) and [third layer](third.json.gz) releases,
the [census](census.json.gz) and the [additional words](visits.json.gz)
that change on enabling 137. It pairs each issue with the receipt
on that contact, recomputes each mark and tests the plans separately.

For the native follow-up use **python3 -IBu transfer_native.py** and
**python3 -IBu census_native.py** with the reference build and NumPy.
The latter runs all 504 releases in both orders, unmarked, with the
first three bits, and with all five. Removing the detector labels
recovers every ordinary payment and both counter readings. Changing
the passive registration also preserves the original purchases,
meters and compact probes. No service tick is read as elapsed time.

[Two returns at 46](LOOPS.md) carry the price on 51 further
releases even though the entire path stays unchanged. The measured
loops constrain a duration comparison at observer 69.

[A second purchase](survey/README.md) lets three observers close
a different buyer comparison on actual receipts. It also tests
which distinctions survive delayed replacement.
