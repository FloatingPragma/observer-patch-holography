# How much of 27’s clock can the neighbours reconstruct?

**2a and 2b · Bounded Level 202, seed 1477, q97.** Hide
observer 27’s entire journal after a purchase. From their own
payment records, eighteen neighbours fix **272 of 312** new
arrival positions exactly. Their bounds include all 40 others.
The same people can also predict when the *instrument* will
change its answer. Reversing the priority for simultaneous
inputs at 27 changes 184 positions they can predict both ways.

## What was withheld

Start from the [three releases](SOURCE.md) at receipt 57 of
observer 18. The original purchase gave seven units to each
of twelve buyers. In the [reserved test](HIDDEN_PLAN.md), move
one unit from 46 to 14, keeping the total at 84. Use the signed
local sequences of issues and receipts with partner identities
within three contacts of 27, excluding 27. These eighteen
observers know which of them paid 27. Each can also see payments
it received from 27. The predictor never links these latter
receipts to one another through 27. Supply the registered
input priority at 27. Withhold its book, all carried clock
marks and all numerical dates.

The test reconstructs one book from other completed books.
The audit reads the full files to check the settlement and
score the predictions. No prospective forecast from the opening
alone is claimed. A and C repeat some of the same observations.
These totals count payments, with no independence assumption.

## How a position follows

1. All eighteen start with a resident. The purchases enter at
   the cut. No further funding or blocking intervenes. A receipt
   therefore forces a payment at the next opportunity. A run
   of receipts belongs to one intake. A run of issues splits
   after every third issue, since a further issue without an
   intervening receipt requires the preceding service to be full.
2. Match each transfer between visible observers by directed
   occurrence number. Its two entries share a service position.
   Consecutive local blocks are at least one position apart,
   exactly one from intake to next issue. Positions express
   order in the alternating service rule. They carry no unit
   of elapsed time.
3. Add these difference inequalities along every path, using
   equalities in both directions. A positive lower bound on
   the separation of two issues to 27 forces their arrival
   order. Zero also suffices if the first sender wins a tie.
   For each payment count one plus the forced predecessors
   and subtract the forced successors from the total. These
   are safe lower and upper ranks. An intervening rank need
   not extend to a legal settlement.

| Purchase | Arm | Receipts | Exact | Drop the immediate response | Reverse priority, exact | Forced changes |
|---|---|---:|---:|---:|---:|---:|
| Original | A, C each | 104 | 92 | 29 | 92 | 64 |
| Original | B | 104 | 94 | 22 | 95 | 62 |
| Moved | A, C each | 105 | 91 | 24 | 91 | 64 |
| Moved | B | 102 | 90 | 19 | 90 | 56 |

The three direct neighbours alone fix zero positions by this
method. The immediate response raises the changed purchase from
67 to 272 exact answers. On the original purchase this resolves
[the three missing arrivals](EXCHANGE.md#hide-one-return).
Adding the opening credits 104, 104, 103 to ranks 70, 73, 70
gives 174, 177, 173. With opposite priority the answers are
176, 179, 175. All other observers’ compact payment words
after the cut remain identical.

## A second readout that survives the priority change

At each payment from 27 to 12, ask how many receipts 27 has
already counted since the cut. Compare the service containing
that payment at 12 with all the issues to 27. An issue and an
intake at 27 use opposite lanes, so a weak ordering between
these two positions is strict. The bounds give **98 of 113**
exact counts on the moved purchase and 100 of 111 on the old
one. All other counts lie inside the bounds. This is an
additional comparison after the design was fixed.

A direct payment carries 27’s current credit to 12. No newer
credit can already have reached 12. The two native mark
registers confirm the predictions. On both purchases, at the
end of every intake at 12 and 27 the receiving credit and
latest peer mark survive reversal. The count and maximum over
a complete group are insensitive to its internal order.
Individual receipts can still distinguish the settings.

## Which short intervals contain a return?

For A on the original purchase, start at a receipt on one book.
Take the first receipt at the peer carrying at least that mark.
Take the first receipt back carrying at least the peer’s new
credit. Restart immediately there. Count completions through
the right endpoint. Each triple below reads home → peer → home.

| Home | Interval | Threshold returns | Requiring exact marks on both legs |
|---|---|---|---:|
| 27 | 174–176 | None | 0 |
| 27 | 176–180 | 176 → 225 → 177 and 177 → 230 → 180 | 1 |
| 12 | 224–225 | 224 → 174 → 225 | 0 |
| 12 | 225–230 | 225 → 177 → 230 | 0 |

Reversing priority changes the third triple to 224 → 176 → 225,
which also passes the exact test. Exact counts concern a train
with immediate restarts. Allowing a fresh start at 179 permits
another exact return by 180.

These returns carry information about order. They give no
independent duration standard. On the original A book, 27
issues nothing between receipts 174 and 176. In a comparison
using local order and arbitrary positive delivery delays, move
174 and 175 later, arbitrarily close to 176 in order. Keep
all other dates fixed and increase the two inbound waits.
Every mark, payment and return count survives. A physical
delay prediction still needs an independent restriction on
the timing of those events.

Run **python3 -IBS listener.py** to [check](listener.py) the
[earlier books](source.json.gz) and [new records](listener.json.gz).
Run **python3 -IB listener_native.py** with the project dependencies
to [repeat](listener_native.py) all twelve preparations in both
traversal orders. The mark registration uses the physical homes
12 and 27 from the opening. The priority control also starts
at the opening. It changes a detector setting on the same law.
