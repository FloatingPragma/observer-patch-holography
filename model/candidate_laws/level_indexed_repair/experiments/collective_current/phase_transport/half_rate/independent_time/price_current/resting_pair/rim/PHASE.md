# Does changing the phase convention rescue the forecast?

**2a · OW-03.** At rim site **63134**, with A alone, exactly the same five successive readings occur twice on U's clock. The priced frequency requires opposite phases on the two occasions. No change of phase origin or readout using just these five readings can repair this discrepancy.

[Free measurements](README.md) · [Timing](TIMING.md) · [Replay](phase.py)

## Two measurements on the same release

Use the [earlier current calibration](../../README.md#fix-one-detector-on-a-reference-and-a-single-launch). Compare it with a local reading. At each intake U records a bit saying whether C paid alongside the clock payer. On a P intake, read +1 for yes and −1 for no. On an S intake use the preceding P bit and today's S bit. Read −i for 00, +i for 11 and +1 for either mixed pair. Nothing later enters. This second reading was examined after the new runs.

The [checker](phase.py) recovers that table using just the 0, 54 and 2 passive releases on the first patch and confirms agreement with the current phases on all 96 original openings in ordinary priority. On the 120 new releases it checks all twelve marks separately against the **original** prediction from the resting job.

| Forecast from the bill | Complete releases passing |
|---|---:|
| Both raw currents at every mark | 80 |
| Phase from both currents at every mark | 83 |
| Phase from U's local bits at every mark | 112 |

All 83 current-phase successes also pass the local test. All 37 other releases have a pair outside the six calibrated values. Sixteen also have a calibrated pair giving the wrong phase, ten of them while U's local reading still agrees with the forecast. The local test is a different observable. It cannot change the [planned score](../RIM_PLAN.md).

## A comparison that does not use the starting angle

On 63134 with A alone, take the windows P7 through P9 and P8 through P10. Each has current pairs (−2,0), (2,0), (−2,0), (2,0), (−2,0) and bits 01010. Both end on P. Any fixed reader given just that window must give the same answer each time. A single saving predicts a quarter turn per mark. Over two marks a nonzero phase must reverse. The [clock checks](TIMING.md) give equal spacing on this history. The contradiction holds for either orientation and every continuous frequency alias with this sampled step. A longer memory, a separate counter, more records or a change of the actual frequency remain possible.

## How much history could fit this finite file?

Keep the prescribed start at P5. At each mark give the reader up to the last $k$ pairs including the current one, truncating at P5. Pool all 1,440 marks. No trial label, absolute index, bill or grant site enters. Among identical inputs, the fewest wrong phases is the count minus the largest count of any one required phase. Choosing a most frequent label separately for each input attains the sum. The second line also gives the reader those $k$ companion bits and the current payer P or S.

| Inputs | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Current pairs | 46 | 14 | 6 | 4 | 2 | 1 | 0 |
| Pairs, bits and payer | 22 | 12 | 6 | 4 | 2 | 1 | 0 |

At six, 63134 with A alone ending at S10 and B alone ending at S9 give identical inputs but require +i and −i. At seven, the finite table can memorize all the answers. That zero is an in-sample optimum. It provides no evidence for a seven-mark physical detector. Run `python3 -IBS phase.py` here to reproduce both comparisons.
