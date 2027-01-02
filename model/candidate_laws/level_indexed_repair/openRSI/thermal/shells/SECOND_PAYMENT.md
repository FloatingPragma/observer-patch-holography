# Which return can 3251 recognize alone?

**2a and 2b · OW-26 and OW-27.** On 135 preparations, observer 3251 has the [same local record](CROSSING_RETURN.md) of a pulse and two returns. To find out which return followed 2901's receipt it had to ask other observers. A second signal now lets 3251 answer on its own. The decisive setting needs three extra units on a fresh copy of the preparation.

[Prediction before acquisition](SECOND_PAYMENT_PLAN.md) · [Native purchases](acquire_second_payment.py) · [Signed records](second_payment.json.gz) · [Replay](second_payment.py) · [Reading the contents](PAIR_MARK.md) · [Time differences](RETURN_DIFFERENCE.md)

## The local question

Use the bounded Level 202 preparation, seed 1477 and placement zero. Start after low and twenty common grants. Of 209 individual purchases that fill 4230, take all 135 whose untreated pulse from 2893 reaches 3251. The other 74 have no start reading. Include a separate blank. These choices and the copies are laboratory inputs.

1. At 3432, buy one unit on receipt 11 from 3249. Issue to 3251 and 3249.
2. At 3070, buy two units on receipt 18 from 3249. There is no other support after launch.
3. At 3251, start on receipt 18 from 3432 and pay 3434 as usual. **Which replies appear before the next issue?**

| At 3251 | Donors | First untreated gap, transfers | Untreated result on the shared chain |
|---|---:|---:|---|
| Main only, from 3434 | 90 | 4 | Credit 19 precedes the mark at 2901 |
| Both, in opposite order at opposite priorities | 3 | 8 | The mark precedes 19 |
| Reference only, from 3432 | 42 | 10 | The mark precedes 19 |

The blank gives reference only. This is setting 8. The [deleted loops](LOOP_WORK.md) predict the three paths from preparation receipts. The [two lotteries](DONOR_PRICE.md) even match the mean input under every admitted internal pricing. The probability of main alone differs by **87.9853 percentage points** under those supplied weights. The effect survives matching an amount of work. Its location and earlier payment history can differ.

## Vary the reference

The reference goes from 3432 through 3249, returns to 3432, goes to 3621 and back, then reaches 3251. Relative to setting 4, setting 6 inserts a return from 3249 via 3428. Setting 8 inserts another via 3070 before that one. At 10 and 12 the trip through 3070 itself includes a visit to 2899 and then, at 12, to 2730. Settings count transfers from the split less the common starting link. Each uses three extra units on triggers defined in the [plan](SECOND_PAYMENT_PLAN.md). Neither a date nor a gate is imposed on 3251.

| Setting | Main alone | Both | Reference alone |
|---:|---:|---:|---:|
| 4 | 0 | 90 | 45 |
| 6 | 90 | 0 | 45 |
| 8 | 90 | 3 | 42 |
| 10 | 93 | 42 | 0 |
| 12 | 135 | 0 | 0 |

Withhold the two units at 3070, withhold all three or move one of the two to 2897 on receipt from 3070. All three controls give main alone. The moved unit still gives a second payment from 3432. Every row uses both priorities and traversals. The archive has 1,088 trials per priority including blank and controls. The two traversals give identical books.

## Where the comparison interferes

Through each reference payment its sender has the same prefix across donors at that setting. In particular 3432 receives from 3249, 3249 and 3621 on credits 11, 12, 13. Its book through its second payment to 3251 agrees **even across the five settings**. Equal numbers of local receipts do not specify which reply wins.

The reference and the main path have disjoint interiors. Nevertheless one forecast about the losing route fails. At setting 4 against the ten-transfer main path (42 donors and blank), the reference gets back early enough to make 3251 pay 3072. This adds an intake at 2901 from 3072 alongside the one from 3074. Exclude this comparison from timing transfer. For every other main path in the table, each interior worker agrees with its untreated prefix through its own last issue on that path. A further receipt from 3072 at 2901 can precede the main reply at 3251 even after 2901 has finished its part. This includes **every setting 8 comparison**.

Two receipts before the next issue establish a grouping in the local book. Their effective time separation needs calibration. The [timing test](RETURN_DIFFERENCE.md) uses that distinction. No free fall or optical identification follows from this order test.

Run `python3 -IBS second_payment.py` here. With law dependencies, `python3 -IB acquire_second_payment.py` repeats the acquisition and compares the uncompressed archive.
