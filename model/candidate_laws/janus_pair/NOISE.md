# Which errors can the neighbours explain?

[Janus Pair](README.md) · [Plan and follow-up](PLAN.md) · [Original experiment](split.py) · [Corrected prediction](noise.py)

## 2a · Change the correlation alone

Use 80 homes and one reversal at home 0. Keep the same request for the two comparisons within a page and independent uniform requests between pages. Share the opening probe. At each subsequent page independently draw the second pole afresh with probability $s$. Both marginal instruments retain their own Janus law. As in the original [release](release.py), trace the forecast address using only the preceding proposals and right input signs. Compare a neighbouring address selected before unsealing and count errors of the earlier local forecast at all homes.

[Split results](split.json), 128 releases per row, matched seeds 14185300 through 14185427. The recovered path can itself change under the split.

| Split probability | Forecast ends away from 0 | Negative at forecast | Negative at neighbour | Only one negative at end | Wrong local forecasts / 112,640 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 97 | 128 | 0 | 128 | 0 |
| 1/8 | 99 | 88 | 41 | 0 | 6,454 |
| 1 | 94 | 53 | 62 | 0 | 40,560 |

The original forecast assumes a common probe. Even occasional independent questions destroy the exact protection. With a possible split and an oblique question both sign comparisons have full support on either input sign. Thus the same fresh reports can be seen with either preparation. For any finite book with a possible split at every later question, choose the next request off the input axes in both histories and repeat. Earlier unmasked records can still identify the launch.

## 2a and 2b · Account for the excess

There are two ways to lose the sign. First consider the new comparison alone. For signed inputs on one axis let $c$ be the cosine to the question. With independent poles the expected product of decisions equals the input sign product times $c^2$. The [exact sum over independent pole pairs](test_pair.py) gives error zero on the two collinear directions and $2/5$ on the other ten. The fresh error probability is therefore $s/3$ and the mean multiplier is $\rho=1-2s/3$.

At $s=1/8$ this alone predicts about 4,693 discrepancies. The extra failures in the table prompted a separate [test](noise.json). At exchange the earlier sign from $j$ arrives at $i$ multiplied by $D_iD_j$, where $D=y_Ly_R$ is measured on the preceding page. Apply this correction only to the prediction. Keep the repair, all the old data and both scores.

The probability that $D$ is negative is $s/2$. For a fixed request, simultaneous reversal of the two poles leaves $D$ unchanged and reverses the right input sign. Hence selecting exchanges by these input signs does not bias the two independent $D$ values. Their mismatch probability after launch is $s-s^2/2$. On an exchange after launch the original error rate is

$$
s/3+\rho(s-s^2/2).
$$

At a stay or on the transition out of launch it is $s/3$. Thus at the one-eighth split, 14.91% is expected on later exchanges and 4.17% after correction. The first 80 questions after launch per run have no exchange penalty. Each of the remaining 800 comparisons per run incurs that penalty with probability $1/6$. This gives 6,527 raw discrepancies in expectation at the one-eighth split and 40,391 at full split.

| One-eighth split | First 128 | New 128 from 14185600 |
| --- | ---: | ---: |
| Later exchange errors before correction | 2,429 / 16,948 | 2,616 / 17,166 |
| Later exchange errors after correction | 665 / 16,948 | 738 / 17,166 |
| Errors removed / introduced | 1,835 / 71 | 1,957 / 79 |
| All errors before correction | 6,454 | 6,598 |
| All errors after correction | 4,690 | 4,720 |
| Corrected error rate, one standard error | 4.164% ± 0.061% | 4.190% ± 0.063% |

The error bars use the sample variance of 128 per-release fractions. The [replay check](test_noise.py) requires identical original book digests, including all misses, and tests both predictors on every combination of earlier signs. In the first sample the transition immediately after launch had 488 errors in 10,240, about three binomial standard deviations above the predicted 427. The new block had 434. The first block informed the correction. Only the second tests it on fresh books.

## Forecasting the last answer without opening the earlier decisions

An exchange changes more than the address. Along the proposed route a stay multiplies the carried sign by the product of the two input projection errors and the two request signs. These are parts of the same comparison, giving mean $\rho$. At an exchange the input projections at the departing home combine with the request signs at a **different** home. For a common draw each product is one. On an independent draw each product has mean zero. Independence between homes gives mean $(1-s)^2$ for the exchange multiplier.

These means also apply conditional on the proposals and right input signs. At a fixed question the two products are unchanged by simultaneous pole inversion. The sign used to select the exchange is fair under that inversion. Averaging the fresh question gives the same means whatever the input axis. Iterate conditional expectations starting from the shared opening. For $m$ exchanges among the ten intermediate transitions and a final fresh measurement the negative probability at the forecast address is

$$
\frac{1+\rho^{11-m}(1-s)^{2m}}{2}.
$$

The [path histograms](noise.json) predict 82.78 and 82.39 hits. The observations are 88 and 82. For each block separately the observed fraction has a conservative 95% half-width of 0.121 about its conditional expectation by Hoeffding's inequality under independent releases. The prediction addresses a statistical contrast once the two probes can disagree. It cannot certify a unique object in those records.
