# When will the reply reach each clock?

**Observer 62725 reads ten beats for the same four waits that usually give eight.** The extra beats occur on two of the three contacts carrying the reply. A reader with the unmarked records within five contacts of the writers can predict which copy arrives first, including its payer, entry, intake and credit, on every tested shot.

These are bounded Level 202 preparations of level-indexed repair v0.1. The final law remains open. The striped opening, three releases and local label writers are supplied. No pilot funds the clocks. No service date enters any forecast.

## 2a · Calibrating on the opening payments

At 62737 (F) count a [witnessed beat](RETURN.md) when a payment immediately after one intake earns an immediate reply in the next. The witnessing neighbour can change. Two other observers count the same way, using witnesses inside their own groups. Follow F's payments to 63112 through 63201 to 63206 and its payments to 62742 (R) through 62739 and 62748 to 62725. Each relay must make the chosen payment immediately after the receipt.

The [first plan](DATES.md) used the first two payments to calibrate. Read the intake that funds each payment at F and the intake carrying its report at the far end. In twelve sets of four runs the [reader](dates.py) finds the following.

| Reader | Calibration | Payment 8 | Payment 9 | Payment 10 |
| --- | --- | ---: | ---: | ---: |
| F paying 63112 | 1, 3 | 15 | 16 | 19 |
| 63206 | 2, 4 | 16 | 17 | 20 |
| F paying R | 1, 3 | 15 | 17 | 19 |
| 62725 | 3, 5 | 17 | 19 | 21 |

The two offsets predict the later marks including the different middle events. F paid 63112 before paying R, with a receipt in between. The two outer intervals each contain four witnessed beats. Between the starts of intakes 16 and 17 at 63206 the credit rises by two, then by four up to intake 20. The opening credit difference of three per two beats would give a different split.

### First messages and the failed prediction

F writes two fresh request bits at intakes 15 and 19. R writes a different answer to each on hearing it, or after one or two further receipts from 62741. Record the first local receipt of each bit. Erasing the payloads restores the silent control's payment records. At each of the twelve settings the request forecasts hit all twelve remote dates. **Four of the eighteen reply dates miss.** Here are the actual reply intakes.

| Reader | Prompt | One wait | Two waits |
| --- | --- | --- | --- |
| 62725 | 17, 21 | 19, 23 | 21, 25 |
| F | 18, 22 | 18, 22 | 19, 24 |
| 63206 | 18, 22 | 20, 24 | 20, 26 |

The plan expected 63206 to hear prompt replies through 63201 on 20 and 24. They come through 63205 two beats earlier. The second answer with two waits arrives at F one beat later than predicted and at 63206 two beats later. The table keeps these failures. A clock can keep counting while a signal changes route.

## 2b · Using the other observers' records

The [second plan](COPIES.md) separates two questions. Can 62725 alone read the wait count? Can nearby observers predict first arrivals using a separate exposure with the writers silent? Use traffic radii 64 and 70, windows three and seven wider, launch gaps 2, 4 and 6, two requests and five waits from zero to four. The [forecast digest](nearby.py) was fixed from the twelve unmarked preparations before the sixty marked runs.

**The single clock.** The gap at 62725 equals twice the number of waits in 118 of 120 comparisons. All intervening beats have witnesses. The exceptions occur in both windows at radius 64, gap 6, on the second request with four waits. F writes at entry 81 and R answers at entry 102 in both radii. The corresponding unmarked books at F and R each agree through entry 103. At 62725 they agree through entry 613. This observer hears the request on intake 29 and the answer on 39 or 37.

| Traffic radius | R to 62739 | 62739 to 62748 | 62748 to 62725 | Arrival entry at 62725 |
| --- | ---: | ---: | ---: | ---: |
| 64 | 5 | 1 | 3 | 116 |
| 70 | 3 | 1 | 1 | 110 |

Each column counts signed immediate passages between the receipt enabling a copy and the payment carrying that copy. The first two contacts use payment 18 in both runs. The last uses payment 20 or 19. Two extra passages before the first transfer and two before the last account for the difference of two beats. This comparison concerns which departures carry information. It gives no extra distance or gravitational delay.

**The neighbourhood.** The [checks](arrivals.py) match all 600 first receipts. Count two destinations for the request and three for the reply on each comparison. The 240 request readings repeat the same requests across five reply settings. These are exact checks of records, not independent samples. In the prompt gap 2 trials the early path to 63206 goes through 62739, 63116, 63119, 63114 and 63205 from R. It takes six immediate passages.

### Why can the reader exclude an earlier copy?

1. Match the nth payment on each directed contact to the nth receipt. Once a station learns a bit, it sends it on every later issue. For each neighbour, forward the earliest issue after acquisition. If an earlier copy is found, repeat from the earlier entry. Entry numbers decrease on every improvement and there are finitely many. By induction on the hops of any possible route, the resulting receipt is at least as early as that route's receipt. Every update uses a real payment. The calculation therefore gives the first copy inside the panel.
2. Count [signed passages](README.md#why-the-inference-works) from the payment triggering the writer to the candidate arrival. An immediate issue after the intake advances one service opportunity between opposite lanes. A reversed comparison subtracts one. Thus a connected path fixes their separation in these steps. Every transmission after the triggering payment needs at least one such step. This is a bound on the number of possible transfers under the law. It makes no assumption about their physical durations. The launch stations are excluded from this timing argument. The request to R uses just one step.
3. In the original nine-contact panel every predicted separation is at most nine. An outside route needs at least ten transfers to leave. In a smaller panel add the minimum number of incoming contacts back to the reader to the minimum number to leave. If that sum equals the separation, an earlier or competing outside copy requires immediate issues all the way out. Test that possibility using just the enrolled senders. When this argument cannot decide, keep the forecast separate from the proof.

| Contacts around both writers | Enrolled stations | Correct first copies | Earlier outside copy excluded by this test |
| ---: | ---: | ---: | ---: |
| 3 | 24 | 576 | 392 |
| 4 | 38 | 600 | 510 |
| 5 | 54 | 600 | 600 |
| 9 | 150 | 600 | 600 |

The smaller panels are retrospective. At three contacts the 24 misses include the prompt shortcuts. No exclusion failed. This test supplies a finite calibration of first receipts and a reason the simple conversion breaks. It leaves the duration of a beat in proper time, a comparison under free motion and the rest energy scale open.

## Reproduce

Run `python -IBS dates.py`, `python -IBS nearby.py` and `python -IBS arrivals.py` from this directory. With native dependencies run `python -IB date_runs.py`, `python -IB near_runs.py` and `python -IB near_runs.py --marked`. The latter compares the payment entries of every enrolled station to the unmarked control through settlement and retains the endpoints.

| Archive | SHA-256 |
| --- | --- |
| [First comparison](dates.json.xz) | `d6485d0bfc3e426d4312f794516657a1cae67cf767eedc3a7cb33647ab422897` |
| [Unmarked panels](near.json.xz) | `fde0b17e508c8448b07c8d16c187b784a01bdfecd30600ddde4cc6aaa784b4ee` |
| [Writer settings and endpoint books](arrivals.json.xz) | `d6d9342589e723b72d81d02fc879b0f926894b6cdf4d416320126044e431bbcd` |
