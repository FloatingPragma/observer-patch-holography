# A bill predicts three returns in twelve clock units

**2a and 2b · OW-03 and OW-30.** In every single-grant trial, the reader on the funded arm gets the companion pattern **1010101010**. On its own clock, the second and eighth marks are three repetitions apart. Under the [restricted timing comparison](../tempo/README.md) these three repetitions take exactly $12q$. Their **average** duration is $4q$. Establishing every individual half period needs a further assumption about how earlier history affects the reader and its two clock payers.

[Replay](timing.py) · [Purchases and free continuations](accounts.json.gz) · [Plan](PLAN.md)

## How to make the prediction

Use the [six-payment test](PLAN.md) from release at the first and last appointments, over all 64 launch triples on bounded Level 202 and complete Level 5. Compare both scans. Buy on a separate copy after the first two new intakes. Where the two V bills are 1 and 2, choose the arm with the smaller bill. Predict alternating companion payments at U on that arm, starting with presence. Its own bill is $2-z$ grants where $z$ is the companion bit at release.

The prediction uses no launch or funding label. The first two intakes contribute to the bills. The following eight are read from the free continuation. The comparison is retrospective. All 1,024 selected records agree, including 768 on the 48 additional launch triples. The second scan repeats the first.

## How much timing transfers?

Write $q$ for half the first intake gap at the left reader on the blank. Calibrate separately on each mounting. Give each intake a date. Keep the blank-calibrated passages of senders with the same complete history through their issue burst as on the unmodified copy. For other bursts compare the two destinations whenever a common departure and the blank flight difference fix their relative dates. Withhold every post-release issue of any funded station from all timing comparisons.

These paths imply a date $2jq$ after the starting primary intake for the following numbers of single-grant records.

| Mark $j$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Of 1,024 | 1,024 | 1,024 | 896 | 832 | 256 | 832 | 256 | 1,024 | 544 | 832 |

The table uses all ten intake histories for comparison. It certifies **7,520 of 10,240 dates**. At least **2,016** can genuinely move in this restricted model. To check this, join every unchanged passage and every pair of destinations in one burst, even without a calibration certificate. Continue to omit the funded stations’ new issues. Where a mark remains disconnected from the starting mark, begin with equal positive handling and flight times. Shift its whole connected component by a small amount. All unchanged passage times and all shared departures still fit, allowing a different handling delay for a changed burst. Strict order and positivity survive. The other 704 dates are unresolved by these tests.

## If the current payer set determines the wait

Now allow a calibrated passage whenever the **current** payer set matches the blank comparison, even if the earlier history changed. For the selected arm, each gap has a direct return through S or P, alternating from S. Each leg costs $q$ in the [corrected calendar](../../../../../dates/README.md). Both leg signatures are covered by the blank. The sum $2q$ at U is independent of station offsets. This uses only U and those two payers on the trial after calibration. It gives five pairs in the measured window.

These direct returns also time all ten intakes on both arms without funding. Thus the equal-spacing assumption in the [clock and price test](CLOCK.md) holds on the tested single-arm and unfunded records under this hypothesis. The same current payer set need not imply the same wait outside this model.

Across all 512 appointments, four funding choices and both readers, the extended comparison dates all **40,960** new intakes at $2jq$. Here are counts of entire ten-intake records, out of 1,024 per row.

| Funding relative to U | Restricted comparison | Direct S and P returns with current payer sets | With other calibrated paths too |
|---|---:|---:|---:|
| Neither | 1,024 | 1,024 | 1,024 |
| Only U’s arm | 256 | 1,024 | 1,024 |
| Only the other arm | 512 | 512 | 1,024 |
| Both | 64 | 512 | 1,024 |

When the right arm receives a grant, the left reader lacks a complete series of direct returns. With both grants, 320 left records include an intake with the wrong set of clock payers. Counting an intake does not certify its signal. Only the right reader keeps the alternating ten-mark pattern with both grants.

Run `python3 -IBS timing.py` here. Matching uses direction, ordinal and payload. The checker verifies both scans before sharing the timing calculation. These dates give no duration for the laboratory stop, physical second, alias count or conversion from saved grants to rest energy.
