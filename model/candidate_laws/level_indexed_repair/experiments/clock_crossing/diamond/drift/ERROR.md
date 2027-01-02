# How far are the six directions from a quadratic signal?

**Level-indexed repair v0.1 · 2a and 2b.** With arbitrary fixed station charges and arbitrary clock readings, the twelve measured links require more than 1/97 relative error in squared travel time from any common positive quadratic form in the chosen contact chart. This is a sharp infimum on those links. The final law remains open.

## One window, two sides

We used the [same settled books](README.md) for a [follow-up](PLATES.md) fixed at `2efd70da79` after the moving experiment. Put

    a = (1,0), (0,1), (1,−1)
    b = (1,1), (2,−1), (−1,2).

For each corresponding a and b the four stations are p, p+4b, p+7a, p+7a+4b with p=−3a−2b.

| Pair | Complete Level 4 | Bounded Level 202 |
|---|---|---|
| First | 52, 900, 1016, 664 | 3084, 920, 1110, 66 |
| Second | 590, 854, 1618, 754 | 2422, 1322, 1348, 210 |
| Third | 968, 1616, 880, 904 | 1576, 1588, 1570, 732 |

Take station 52 at close 2, for example. At 1016's close 9 the original credit 6 from 52 is present. At 52's close 16 the credit 27 from 1016 is present. On the other side, 900 at close 9 knows only credit 3 from 52, and 52 at close 16 knows only 24 from 900. Read these as four comparisons of records. We never infer a reply triggered by news that failed to arrive.

[The reader](plates.py) repeats this comparison at all twelve corners, with start k and local endpoints k, k+h, k+2h on alternating stations. All legal starts through close 25 are included. Each count below is per level and priority, with one window counted for a particular corner and side. The two legs always agree.

| Gap h | Windows per kind of side | Both legs along 7a | Both along 4b |
|---:|---:|---|---|
| 6 | 156 | Miss | Miss |
| 7 | 132 | Hit | Miss |
| 8 | 108 | Hit | Hit |

All 3,168 windows matched the prediction. They overlap. On ordinary priority 24 separate native monitors per level give another 600 comparisons per level at the last payer. As in the original experiment, each placement keeps every ordinary book identical through settlement. The new archives give the station addresses, fingerprint and monitor reports. Run `python3 -IBS plates.py` for the offline check and `python3 -IB acquire.py --plates` for the native comparison. SHA-256 of the decompressed bytes follows.

* [Level 4](corners4.json.gz) `9e92b44bd44400bfed17b4812a908daf999e754fcbba7f0fac3eff6b80906b21`
* [Bounded Level 202](corners202.json.gz) `dfb7579e9d1ef6d4024a5eca86f0d953e55d3994fe1304aba360f96e0cf2021d`

## The bound without clock calibration

Let the threshold from i to j consist of a fixed sending cost at i, a flight time L and a fixed intake cost at j. Require the report exactly when the date gap covers that threshold. For any one start k, let W be the duration from close k to close k+14 at a corner. The two hits give a sum of directed thresholds at most W. The two misses give a sum strictly greater than W. Sum over the four corners of one panel. Every station is a sender twice and a receiver twice on each side of the inequality. Every fixed cost cancels. There are eight flight terms for each direction class.

Suppose a single positive quadratic form Q describes the squared flights in this chart to relative error e, meaning

    (1−e)Q(z) ≤ L² ≤ (1+e)Q(z)

for each directed link with displacement z. Even different errors per link are allowed. For e below one, the corner sum forces

    49(1−e)Q(a) < 16(1+e)Q(b).

But the sum of b bᵀ is three times the sum of a aᵀ. The three inequalities therefore imply 49(1−e) < 48(1+e), or **e > 1/97**. A common linear embedding into additional Euclidean dimensions still induces a quadratic form in the two coordinates. A nonlinear placement, changing delays, arm-specific handling and unreliable forwarding remain possible.

## Why the strict bound is sharp

Write G(x,y)=x²+xy+y². For 0<δ≤1 give the appointments their own close numbers as trial dates, set charges to zero and take the norm

    L(z) = max(√G(z), (7+δ) H(z)/8).

H is the [contact norm](../VOLUME.md). This gives exactly 7 on the measured 7a links and 7+δ on the 4b links. It reproduces all the integer close comparisons and latest closes on those links. This construction concerns the named comparisons alone. It leaves individual intake slots and other arms unconstrained.

Since G ≤ H² ≤ 4G/3 (rotate to x,y≥0 and use (x−y)²≥0), the ratio L²/G lies between 1 and c=(7+δ)²/48. Take Q=(1+c)G/2. Then e=(c−1)/(c+1) tends down to 1/97. This explains why one cannot quote the larger continuous discrepancy from these twelve links.

If one separately assumes the exact continuous flight L=H in all directions with no delays, the corresponding optimum is **1/7**. The same three sums now require 4(1−e) ≤ 3(1+e), by bounding Q(b) below by 4/(1+e) and Q(a) above by 1/(1−e). The construction with δ=1 attains it. Neither percentage measures a clock error or a departure of physical space from a metric.
