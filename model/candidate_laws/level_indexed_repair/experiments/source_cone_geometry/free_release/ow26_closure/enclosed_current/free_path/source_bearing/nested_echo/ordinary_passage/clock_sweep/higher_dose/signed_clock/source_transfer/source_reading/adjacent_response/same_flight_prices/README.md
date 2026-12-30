# Can two sources steer the first measured step in opposite directions?

Yes, on these two cleared preparations. A grant released at 12 after 95 units of source work first went to 25, farther from source 5. After 97 units it went directly to 5. The sign held on each of six independently purchased work rulers, even when both routes were compared on the very same ruler. Those signs also fix the directions of the first radial velocities for any positive traversal durations. The work rulers come from independent bids at the named stations on copies of the cleared opening. All 42 purchases matched their forecast under both service orders. At 388, one grant bought no issue and two bought the first, as forecast for the largest meter. [Registered prices and controls](https://github.com/FloatingPragma/observer-patch-holography/commit/cf6a98cf73) · [Signed price books](books.json.gz) · [Original free flights](../README.md)

Farther along the 97 flight, the probe went outward from 7 to 18, then to 35 and 52. Each successive range increment was **less than half the preceding increment** on all three rulers priced on that preparation. Observer 35 and observer 52 have equal ranges on the largest meter.

| Work bid at each station | 7→18 range change | 18→35 | 35→52 |
|---:|---:|---:|---:|
| 6 | +0.18288 | +0.04715 | +0.02289 |
| 12 | +0.14438 | +0.07146 | +0.01150 |
| 24 | +0.11251 | +0.05516 | 0 |

These are differences in the square roots of the squared work ranges, in each purchased ruler’s units. On the comparison preparation with 95 source units, the probe missed this passage. Measuring the same four stations there gives a negative middle increment at bid 6 and a larger final than middle increment at bid 12. The source-conditioned sign control thus depends on actual purchases. [Exact numerators and denominators](PLAN.md)

**What clock comparison would suffice?** If each successive interval on this passage lasted at least half as long as its predecessor on a calibrated observer comparison, the effective outward radial speed would decrease twice. For three successive squared-range numerators a, b and c the measured condition is 3√b > √a + 2√c. The reader squares twice with sign checks and verifies it exactly in every case. The remaining premise is the corresponding lower bound on durations for the 7→18, 18→35 and 35→52 intervals. Calibration of these prices as physical distances and of the paid source work as gravitating mass remains open.

A retrospective comparison supplies the precise clock records available for this test. The 97 flight funded at 12 and the earlier [98 flight funded at 0](../../README.md) both went first to 5. Their remaining 39 edges agree. At 18, 35 and 52 the complete source, weak and intervening-probe prefixes match, as do their on-flight books. Before launch those stations had earned 52, 35 and 32 receipts respectively on both preparations. At 7 the earlier prefixes differ even though both contain 91 receipts. This identifies the passages and the comparable records. A matched prefix at a station does not by itself measure elapsed time between different stations.

Run `python3 -IBS forecast.py` and `python3 -IBS read.py`. The reference-law NumPy environment can reproduce the archive with `python -IB acquire.py`.
