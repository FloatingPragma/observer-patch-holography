# Can the same clocks explain signals received before the survey?

**They rule out exact composition of the two radial exchanges on all sixteen preparations under stationary delivery.** Before funding its start signal, observer 66 received five or six payments from 43 and five from 95. The senders recorded their own issue dates. Observer 66 recorded the receipts and their order. The cut is its eighth receipt from 45. The same tickets and dates occur before intervention in the [survey](../README.md) and the [independently archived pulse trains](../../../source_cone_geometry/crossed_clocks/README.md). The result needs only this common prefix. The full undisturbed train is also included as a separate comparison. [Ticket witnesses, intervals and residual bounds](bounds.json)

Use one credit at 43 as the unit. Write q for the duration of a credit at 95 and s for one at 66. Allow an independent unknown offset and a constant delivery delay on each incoming door. A date at either end of a calibration ticket can lie anywhere within its own one-credit window. The test transfers these rates to the controlled survey and evaluates its measured waits and caller spans in those units.

For instance, if 66 hears 43's issue at label a before 95's at b, the difference of the two lane offsets must exceed a−q(b+1). A receipt in reverse order, at sender labels c from 43 and d from 95, gives an upper bound of c+1−qd. Comparing all such pairs bounds q without using the rate of 66's clock. Allowing simultaneous deliveries permits equality and preserves all exclusions below. Two payments on the single 43→66 lane independently imply Δissue−1 ≤ s(Δreceipt+1). [Window proof](Arrival.lean)

| Opening and placements | Necessary lower bound for q from receipt order | Exact funded radial composition would require | Lower bound on composition mismatch in 43 credits |
|---|---:|---|---:|
| 1500, 2, 6, 14 | 8/7 | q = 1 | 1/7 |
| 1500, 3, 7, 15 | 8/7 | q = ½ | 9/7 |
| 1500, 10, 11 | 1 | q = ½ | 1 |
| 1501, 2, 3, 6, 7, 10, 11 | 11/13 | q + s = 1 | 18/13 |
| 1501, 14, 15 | 11/13 | q + s = 1 | 22/13 |

On held placements 6 and 7, 43 issues tickets 653 and 657 at its credits 1954 and 1966. They arrive at 66 at credits 1949 and 1961. Both gaps span 12, so even with full one-credit windows, 11 ≤ 13s. The same lower bound s ≥ 11/13 holds on six held placements. On 14 and 15 two successive tickets imply s ≥ 1. The three funded surveys give the composition residual 2−2q−2s. These bounds rule out zero even if each source placement gets its own clock rates. Each listed mismatch lower bound divided by three is a necessary uniform error allowance per corrected echo span.

The clock fit permitting an arbitrary triangle angle in nine preparations used q = ½. The calibration train excludes that choice throughout. On all eight held placements, receipt order by itself still permits q = 9/10 in both the common prefix and the full undisturbed train. Four of those placements had survived the echo-only fit. The **actual 66 receipt gaps** exclude that remaining radial fit. The joint exclusion concerns fixed per-observer rates, stationary per-door delivery on the calibration train and additive travel after removing the measured waits on the survey. It gives a resolution target for a new clock or signal standard. It leaves variable service, variable propagation and an independently calibrated spatial description open.

Run `python3 -I -S -B check.py` here. It decodes the paid prefix, verifies every ticket against the old train, derives all bounds by exact rational arithmetic and compares them with the three funded echo equations.
