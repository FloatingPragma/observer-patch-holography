# Identify both release sites on one shot

Six catchers can identify **which two of six homes received a grant**, including a double at one home. They need one early opportunity to pay for a job and the price of completing their three jobs. Either reading by itself distinguishes only eight classes. Together the readings identify all 21 unordered pairs on a calibrated opening. The unknown preparation is presented once. [Observer notebooks](books.json.gz) · [Blinded reader](read.py)

## 2a · The measurement

Commission the [occupied ring and its six catchers](../README.md). Each catcher has just completed one full turn of three jobs and has sent one grant back to its neighbouring ring home. Its remaining balance is one. The last signed issue at each ring home certifies which door it will offer next. In ring order the required opening is **(0, 2, 0, 2, 2, 2)**, number 188 in the three-door catalogue. The catchers’ next jobs all pay exterior neighbours. The [chart](../../books.json.gz) lists the actual homes, including home 0 at 32670721 and home 1 at 33358336.

Admit both unknown grants before the first offer. Give ring homes 0, 2, 4 and 1 three opportunities each, in that order, with the other homes parked. Now offer each catcher its first job. A success pays its exterior neighbour and leaves signed entries at both ends. A refusal receives no funding at this appointment. Once all six catchers have answered, resume ordinary local ring offers until the ring clears. Each catcher completes its original three jobs, adding one grant at each subsequent refusal. The catcher records its own first answer and its eventual bill. These are controlled appointments on local books. The protocol uses neither an elapsed travel time nor a global clock.

| Release homes | Catchers that paid early | Six final bills |
| --- | --- | --- |
| 0 and 0 | 0 | 1, 2, 1, 2, 2, 2 |
| 0 and 1 | 0, 1 | 1, 2, 1, 2, 2, 2 |
| 0 and 3 | 0 | 1, 2, 2, 1, 2, 2 |
| 3 and 5 | none | 1, 2, 2, 1, 2, 2 |

The [forecast](forecast.py) uses the three local doors, their known openings and the specified offers. The early exterior job leaves the subsequent ring paths unchanged. Each catcher with a total of $a$ deposits requires $3-a$ extra grants for its three jobs, whether it paid the first one early or late. Its early payment also records whether at least one deposit reached it before its local appointment. Checking all 21 candidate pairs produces 21 distinct joint readings. The decoder sees just the catchers’ early answers and final prices. With all final prices available, it suffices to keep the early answers from catchers 0, 1, 2 and 4. Every set of only three early answers leaves an ambiguity.

## Controls and domain

- **Change the appointment.** If all catchers wait until after clearance, only eight joint readings remain. If the two grants arrive after the early appointment, the same eight-class limit applies. A late (0, 3) produces the complete reading of a timely (3, 5). Known admission before the first offer is a real premise. “Together” here means both grants were admitted before any intervening ring offer.
- **Change a single door.** On recurring opening 26, ring home 1 offers door 0 in place of door 2. Two grants at home 0 give exactly the reading that opening 188 assigns to homes 0 and 1. The two commissioning notebooks distinguish these openings before either science shot. Among the 320 recurring openings, only opening 188 separates all pairs at the specified appointment.
- **Change the amount.** A blank and all six single-home releases fall outside the pair catalogue. The six bills sum to 12 for a blank, 11 for a single, and 10 for a pair.

All 71 preparations give matching notebooks on bounded physical Level 202 collars four and six. Each successful early job has an exterior payee. Every catcher completes exactly one full turn and returns one grant to its ring home. The identified sites are where grants entered the enrolled ring. Translating this into an exchange measurement, a separation energy or a spectral source requires independent evidence for those readings.

Run `python3 -IBS read.py` for the finite identification and bilateral notebook audit. Run `python -IB acquire.py` with the native dependencies to reproduce both collars. A caller commissioning a continuing bank can use `rim_opening()` and `take_shot(bank, ids, pair)` from [acquire.py](acquire.py), then pass its two catcher panels to `classify(shot)`. [Experiment plan](PLAN.md)
