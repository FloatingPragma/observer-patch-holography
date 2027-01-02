# A receipt at 38 predicts who pays 12

**2a and 2b · bounded Level 202, seed 1477, q97.**
After the [balance at 25](../../README.md), park the moving unit
and buy one ordinary release at one of the [168 buyers](../TRANSFER.md).
Observer 38 receives from 23 at its own credit 39. Only three buyers
fit. Each sends the unit on the same remaining 17 transfers to 207,
where **162 pays the same three turns** to measure the deposit.

Yet the earlier journey changes later readings. On fresh purchases at
7, 52, 16 or 33, **12 receives its next payment at credit 164 from
25 or from 5**. Its own payment book before the purchase is identical.
Only the buyer of the earlier release varies between these trials.

| Earlier buyer | Transfers to 38 | At 38, latest from 0 and 23 | Bit from 10 | Next payer at 12 | Later transfers on purchase at 7 / 52 |
|---:|---:|---:|---:|---:|---:|
| 23 | 1 | 153, 58 | 0 | 5 | 218 / 213 |
| 10 | 2 | 156, 59 | 0 | 5 | 216 / 211 |
| 25 | 3 | 156, 59 | 1 | 25 | 226 / 221 |

## How to predict it

Use the first issue or absence of an issue on each earlier single
purchase after parking. For a single extra unit, advance the payer
by one door in its recorded cycle and continue with the recipient.
Stop at a site with no resident or the sink. This uses the calibrated
opening, one grant at a time, and no intervening work. It recovers
all 168 earlier routes. The candidates reaching 38 first through 23
give successive suffixes of

    25 10 23 38 61 38 23 40 63 88 63 90 63 40 65 92 123 90 125 162 207

Register 0 and 23 from the opening. Their ordinary reports at 38
leave starts at 10 and 25 tied. Add a detector at 10 that sets one
payment bit when its own credit reaches 92. A grant at 10 lets it
pay directly at credit 91. An arrival from 25 first advances it to
92. The bit travels via 23 to 38. The detector was chosen on the
earlier records. The laboratory supplies the isolation, the detector
and the purchases. The reading at 38 identifies the route on this
menu without access to the earlier buyer's funding ticket.

At 207's first receipt apply the [closed exterior balance](../../README.md)
with two reference prices before and after. All 15 prices are three.
Continue from the predicted door advances for each earlier release.
None of the next probes reaches the newly occupied 207. The full
routes agree on **504 of 504** purchases on separate continuations.
The earlier start at 25 also reproduces all 168 routes on each of
retention and immediate replacement in the earlier census. These
matches concern contacts. Receipt counts at a given contact can differ.

Changing the earlier start from 10 to 25 changes 25 later routes.
The payer at 12 changes from 5 to 25 on 15 buyers. On purchases at
10 or 23 the final recipient changes from 150 to 250. The measured
price and resting site alone cannot forecast these responses. The
earlier payments changed the doors used later. The transfer counts
establish causal order and path length in payments. Converting them
to proper time or distance remains open, as does gravitational
attraction toward the measured source.

Run `python3 -IBS read.py` to pair tickets, reconstruct the reports
and check the [records](books.json.gz). With the reference native build
and NumPy, `python -IBu native.py` repeats both service orders. Controls
without the detector and the second balance reproduce all contact
words after removing the labels.

## Can a later buyer detect the deposit itself?

**Yes, on contact.** Compare keeping the deposit at 207, withdrawing
it there, and restoring it with a purchased unit. First leave the
balance off this copy. Register **0 and 207** from the opening and
keep the detector at 10. After the source arrives, buy one grant at
162 at a time, waiting for clearance between purchases. Observer 248
reads its first payment, from 207.

* The report from 0 and the detector bit give **(153, 0)** for the
  earlier start at 23, **(156, 0)** for 10 or **(156, 1)** for 25.
* The report from 207 reads **2** for the retained or restored unit
  and **3** for the withdrawal. Add one to predict the price paid by
  162 on the corresponding balanced copy. All six combinations occur.
  With the detector off, the last two origins coincide. The price
  reading still works.

**Why it works.** The first two purchases pay 203 and 125 first.
Neither reaches 207. The third goes straight to 207. This is 207's
second receipt, counting the earlier source arrival. With the earlier
unit still there, 207 now pays 248. After withdrawal 207 keeps this
arrival and pays 248 only on its third receipt during the fourth
purchase. Thus 248 can read a positive answer on each arm without
timing a silence. The detector remembers a payment even after the
laboratory removes the deposited work.

**Why four purchases?** Restrict ordinary buyers to the original
168, with one purchase at a time. The supplied opening fills only
the first five contact layers, all within this menu. The complete
earlier books put every additional paid home up to the parked cut
inside it too. At that cut exactly 166 buyers pay on a fresh grant.
A single journey changes occupancy only at its final catch. After
the source reaches 207, the first later purchase misses 207 for
every buyer. At a fresh catch of that purchase allow all three
possible next doors, or none at the sink. The [replay](contact.py)
checks each second buyer, including repeats. All **84,672 ordered
pairs** across the three origins miss 207 under all **248,976**
cases. Until first contact, withdrawal at 207 cannot change the
ordinary path. A third purchase can reach 207 but on withdrawal its
first arrival stops there. Four are minimal for a positive ordinary
payment **from 207 to 248 on both arms**, without the balance.

On matched copies with the balance installed at the source arrival,
the five measurements close and the ordinary paths agree. The
target's four extra receipts and its payment to 248 shift the later
reading to **248's credit 2**, reporting **6** or **7** from 207.
The meter itself can disclose the difference earlier. The minimum
above concerns the copies without this apparatus. The laboratory
controls clearance and the purchase sequence. No scheduler duration
enters the prediction.

The same `read.py` checks the [further records](late.json.gz).
Run `python -IBu late_native.py` for both service orders and
detector settings, with the balance present and absent.
