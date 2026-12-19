# Three misses in the conditional slope tests

The [initial analysis](study.json) under the [earlier design](PLAN.md)
exceeded three individual 95% allowances on the two 768-start panels.
Retain all three and the initial orientation of the detector.

* For the first report of the first panel the H gain is 1.18938
  against 1 with allowance 0.16517. Pooling both panels gives
  1.11742 with allowance 0.11477. These overlap.
* The pooled Z gain through report 24 is 1.05726 against 1 with
  allowance 0.05211. The error is about three standard errors.
  Neither smaller sample shows the same excess.

## 2a · Audit before interpretation

Reconstruct the first forecasts by multiplying port blocks
directly. Independently recompute the full weighted fits from
the normal equations. Check both gain tests on both large panels
and their pool at opening and through 24, retaining all twelve
comparisons. Give simultaneous 95% bounds for this family.
Include a separate check on the later readings without opening.

For a diagnostic of the Z response, use the same predicted
settings and the same fit weights to read a second radius
estimate from the H channel's Gaussian input. Correct its
noise variance before squaring. It has independent error
from Z given settings and acceptance. Keep the entropy score
separate. On the first report check H with the other input
using its own conditional response. Also reverse the sign
of the angular quadrature to check dependence on the original
axis. Those reanalyses share readings with the original tests.
Keep the answers even where a control also misses.

## 2b · Consequence for the interpretation

The first analysis infers both changes from response functions.
Check whether the positive slope contrasts survive the simultaneous
comparison on the two sets of large settlements. Preserve the
allowance on the discrepancy itself. A detectable gain is a
different statement from an exact response normalization or
stationarity at fixed proper volume.
