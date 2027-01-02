# A warning from the payer, one receipt before the clock changes

**2a/2b · OW-03 and OW-30.** Observer 2018 had received fifteen alternating answers. Would 2041 pay on the sixteenth intake? Counting intakes said **no**. The [forecast from a missing payment](RETURN_PLAN.md) said **yes**. All 64 launches gave yes, and the reverse scan repeated them. The same forecast predicted the seventeenth answer too. The earlier prediction of *when* the delay would start failed.

[First forecast](DATE_PLAN.md) · [First 32 services](third.json.gz) · [New eight](detour.json.gz) · [Replay](third.py) · [Frequency bounds](BANDS.md)

## What the clocks compare

Use complete Level 5, the [single grant and four workers](README.md), and the [blank calibration](TIMING.md). U is 2018. P is primary 1973. S is 2023. C is companion 2041. Fund 2046 once. On an independent copy, witness 2020 needs one grant for its six payments in every new trial. Run the signal copy with no purchase or further grant. Compare two ways of predicting whether C pays at an intake.

* Count intakes since release. Predict yes on odd counts.
* Measure the elapsed interval at U by returns. Predict yes at odd multiples of $2q$, the usual gap. Here $q$ is half the first blank gap at the left reader. Use the directed flights and handling by station and current payer set calibrated on the blank. The sums used below start and end at U or compare two paths between the same endpoints, cancelling clock offsets.

No date uses a payment from C to U at the intake being tested. Neither forecast assigns a reading to an empty date. Acquisition limits count services. The dates come from matched receipts.

## How the first prediction failed

The [original six-mark test](CLOCK.md) failed on 128 trials at the fourth release. The first eleven returns took $2q$ each. At P's intake 19, 1974's payment was missing and the only payment P made went to 1978. The path U → P → 1978 → P → U dated the next intake at $26q$. From the same P burst a direct payment and another via 1974 → 1969 → 1974 → P reached U four units apart. Hence the next intake was at $30q$. Both were triples. The other 896 continuations had direct two-leg returns through mark 16.

The [next test](DATE_PLAN.md) started one appointment earlier. It predicted the same detour at P's intake 19. In fact 1974 still paid there. The first **15** intakes all had direct returns of $2q$ through S and P in turn. All 128 schedules thus missed both of their last two dates. The forecast of C from those *predicted* dates got 1,792 of 1,920 answers. At the *measured* dates the two rules agreed on all 1,920. This was no evidence favouring one rule.

## A test where they disagree

At the end of those records U had just sent to P again. At P's intake **21** the second payment from 1974 was missing. P sent only to 1978. We [recorded the warning and predictions](RETURN_PLAN.md) before extending the trials. These are the new results, including both scans.

| U intake after release | Count predicts C | Forecast date | Elapsed rule predicts C | Payers recorded | Correct date and payer set |
|---|---|---|---|---|---:|
| 16 | No | $34q$ | Yes | S, P, C | 128/128 |
| 17 | Yes | $38q$ | Yes | S, P, C | 128/128 |

The clock certificates can be checked by intake number at each observer. One calibrated leg adds $q$ in the chosen station convention.

1. U20 → P21 → 1978[21] → P22 → U21 adds $4q$ to $30q$.
2. P22 → U21 and P22 → 1974[21] → 1969[21] → 1974[22] → P24 → U22 take one and five legs. Their difference adds $4q$ without assigning a handling delay to either triple at U.

This distinguishes the two forecasts on these records. The 64 launches share one apparatus and the two scans duplicate each other. A classical counter that advances with path length fits too. The records establish the payer response directly. The dates use a hypothesis. If previous history can change waits, even the graph retaining every unchanged passage and common departure comparison in the [restricted test](TIMING.md) disconnects U21 and U22 from one another, U20 and the release in all 128 trials. Small shifts of these disconnected components preserve order and positivity. This rules out a claim that the dates are fixed by those weaker comparisons.

## Reproduce

Run `python3 -IBS third.py` here. With the native engine `python3 -IB third.py --rerun` repeats each purchase and continuation on both scans and checks both archives byte for byte. Run `python3 -IBS late_dates.py` to check the earlier fourth release and the other 896 continuations. Its optional `--settle` mode uses the native engine with site packages enabled. For all 64 fourth-release failures on the first scan, the books match through the archive and U goes on to record 159 or 160 intakes after release. The first later odd intake with C and S followed by P alone is 25–26. The reader kept operating. A return to that pair does not establish frequency rigidity.
