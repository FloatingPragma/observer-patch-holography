# Three observers finish the question on their own clocks

**2a and 2b · Bounded Level 202, seed 1477, q97, moving unit at 25.**
At 14's credit 158, 31's credit 105 and 46's credit 90, each reader
can distinguish four buyers when 12 priced the unit at two turns.
At price three, two of the readers would have received no payment.
A second ordinary purchase gives each reader a positive event on
which to close the trial. **The three agree on five answers, and
there is more information in their records.** Keeping that information
changes the [geometry of distinguishable preparations](RULER.md).

## The measured answers

Keep, withdraw or replace the unit under the [closed exterior
balance](../../README.md). Start the probe on clearance at one of
0, 3, 5 and 25, selected from the [earlier census](../TRANSFER.md).
After it clears, buy one further ordinary release. This sequencing and
the choice of buyers are laboratory operations. The readers have no
timeout and receive no trial label. Each records the first payer and
the two delivered credit reports from 0 and 25. No extra detector bits
are set. The reader's own credit identifies the receipt.

On retention or replacement, 5 pays 14, 46 pays 31 and 71 pays 46 at
those credits. The first two reported counters are as follows.

| Probe buyer | At 14 | At 31 and 46 |
|---|---|---|
| 0 | 157,117 | 157,116 |
| 3 | 156,117 | 156,116 |
| 5 | 156,113 | 158,116 |
| 25 | 156,116 | 156,115 |

On withdrawal, 12 read three turns. Only buyer 5 gives 14 a probe
receipt, from 5 with reports 156,114. The [two original closing
purchases](PLAN.md) give the remaining answers. At 14 the closing
payer is 29. At 31 it is 14 and at 46 it is 31.

| Buyer on withdrawal | At 14 with closer 7 / 52 | At both 31 and 46 with closer 7 / 52 |
|---|---|---|
| 0 | 156,110 / 156,110 | 156,114 / 156,114 |
| 3 or 25 | 157,110 / 154,110 | 157,114 / 156,114 |
| 5 | 156,114 / 156,114 | 157,114 / 157,114 |

Thus all three readers can report the buyer at price two and a single
closure at price three. With the fuller reading, at price three 14
distinguishes the classes {0}, {5}, {3,25}. The other two distinguish
{0} from the rest with closer 7, or {5} with closer 52. Compare
copies at fixed closing protocol. Pooling the three readings gives
the same distinction as 14 alone. It does not erase the fact that
31 and 46 can tell less on their own.

## Which answers are shared?

Consider questions about the twelve settings that **each reader
can answer separately** from its first receipt. For a fixed closing
buyer, 14 can translate its seven readings into 31's six and also
into 46's six. Translating via 31 gives the same answer as going
directly to 46 on every setting. The two translations therefore
also agree for any mixture of settings and after conditioning on
any common event of positive probability. The reverse translation
cannot recover all of 14's readings. With closer 7, for instance,
31 cannot tell buyer 5 from buyer 3 on withdrawal.

The [replay](ruler.py) finds the finest common question. Whenever
one reader confuses two settings, give them the same answer.
Repeat until there are no further identifications. Every remaining
class can be decoded by each reader because no local receipt spans
two classes. At **fixed closure** this gives six answers. Asking
for the **same question across both protocols** gives five, even
when each decoder knows the protocol. On withdrawal 7 joins 5 to
3 and 25, while 52 joins 0 to 3 and 25. Transitivity joins all four.
These are the first two readings tested in the [area calculation](RULER.md).
The third pools all the information available to the three.

This comparison concerns the first receipts and the stated operations.
It preserves the separate dates at which each reader learned the result.
A physical description must also predict what happens when the readers
can ask new questions, including questions about older records.

## New closing purchases

**Held comparison.** The [second plan](HOLD.md) fixed four forecasts
before trying six new closing purchases. On every one of the twelve
source and buyer settings, closing at 18 reproduced 7's three readings
and closing at 16, 33 or 35 reproduced 52's. All 144 individual
comparisons passed, including 48 on withdrawal where closure matters.
The 72 fresh trials and the 24 initial trials all produced a first
answer at each reader. These are deterministic cases in both service
orders. Closing at 79 also reproduced 52 in the control.

**Closing at 0 changes the question.** On withdrawal with buyer 25
all three first answers now coincide with the retained case with
buyer 0. Even their pooled first answers cannot recover the earlier
price. The [delayed replacement test](RESTORE.md) follows the
difference into later experiments. Their three local clocks and
the information each has received suffice to state the test.

## Replay

Run **python3 -IBS read.py**. It checks the source price, buys at the
recorded local versions, matches issues and receipts by contact and
ordinal, rebuilds the inherited reports and checks the [initial](closings.json.gz),
[held](held.json.gz) and [later](restore.json.gz) books. The local
prices are read before any reconstruction of distances.

Run **python3 -IBu native.py** and **python3 -IBu restore_native.py**
with the reference native build and NumPy to reacquire both service
orders. The original probe words match the census after stripping
the earlier monitor labels. The unmarked follow-ups use the same
repair. No scheduler duration is assigned to an observer.

[Predicting the next contact](RELAY.md) tests later receipts on
three earlier relay preparations with identical opening reports.
