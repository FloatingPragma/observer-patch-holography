# Predicting the last word from the first two

**2a · Observer measurements.** At corner 6 of [Return Vote](../README.md), home 3 on the 20-home screen can read directions at (6,0) and (6,3) and predict a distribution at (6,10). Home 13 can do the same on the 80-home screen. The [calculation](DERIVATION.md) gives two unequal logarithmic gaps for unequal directions. Their ratio is irrational. The ordinary detector does **not** resolve them against freely chosen equal gaps in the same basis. The final law remains open.

The [plan](PLAN.md) fixes the twelve local readers, two comparison forecasts and the independent trials. The [reader](measure.py) skips the whole second addition. All 72 conditional count checks pass at a combined allowance of 0.01. The smallest two-sided exact binomial probability is 0.0106. The counts strongly disfavor either losing all information from the first pair or connecting each directly to the last word. Even one outcome forbidden by an ideal model rejects that model. Detector error could alter this test.

| Homes | Bookings | Forecasts | Log advantage over uniform | Observations forbidden by direct connection |
|---:|---:|---:|---:|---:|
| 20 | 8,192 | 98,304 | 4,794.10 | 9,025 |
| 80 | 2,048 | 24,576 | 1,115.92 | 2,223 |

### How much of the spectrum is visible?

Each entry below gives the natural log advantage over the best equally spaced spectrum with the same ordering and basis. Results are rounded to four decimal places. The [receipts](measured.json) include the twelve counts, the trial point as an integer in units of $10^{-10}$ and upper and lower bounds from the [interval check](spectrum.py). The separation threshold was $\log(1000)$, about 6.91, in each comparison.

| First signed dot product | Predicted log gaps | 20 homes | 80 homes |
|---|---|---:|---:|
| $1/\sqrt5$ | 0.61755 and 0.55073 | 1.1739 | **−4.1833** |
| $-1/\sqrt5$ | 0.44730 and 0.28103 | 0.5334 | 0.3887 |

On the positive case at 80 homes the fitted alternative does better. The four results are inconclusive under the planned rule. Equal directions are a separate control where the gaps already coincide. A sharper experiment would require a change of apparatus. Such an experiment could measure the populations, while leaving the question of an advancing phase open.

**1 · Substrate.** The [generator](generate.py) uses the complete Python law at 3341aed7f, the default hold, 8,192 bookings starting at 23140001 and 2,048 starting at 23150001. Every vote and delivery is repeated in reverse processing order. The SHA-256 digests of the manifests of uncompressed books are `a5bdc47bec535174bd6a3928e77548d0f2d046046422ebca31aa2ecb7b440826` and `f315dc4df1879bb27d9b681c2aabf209b33875bde35a1ccadc6a55bac760948d` in that order. The ordinary path has no precommit instrument.

**2b · Shared events.** Both authors of every address agree. Observer 0 recovers the three selected words for each incident home. All final books agree. This checks identity of events. It supplies no calibration of elapsed time.

## Replay

From the repository root with model requirements installed, choose a fresh writable RUN directory.

```sh
m=model.candidate_laws.return_vote.corner_spectrum
python -B -m "$m.generate" "$RUN" --workers 4
python -B -m "$m.measure" "$RUN"
python -B -m pytest -q model/candidate_laws/return_vote/corner_spectrum
```
