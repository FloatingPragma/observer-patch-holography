# How many ticks does the quickest return take?

**One receipt, for every ordered pair of the five observers on every tested date.** In the [first 24 launches](../README.md), five directed comparisons on three cuts had minima of two or four. All five returned in one receipt during the prespecified extension. Every further continuation of these trains has the same cumulative minima. A returned payment increments the sender's own clock at least once.

Each source admits another unit only after the preceding unit clears. Continue the original 24 launches to 192, including the same six source histories on both bounded Level 202 collars. Trace the same unit from its issue, through the target and back to the sender using bilateral issue and receipt records. Several targets can occur on one path. The twelve directed comparisons among W and its neighbours therefore share launches. They count target visits, with no assumption of independent trials.

| Collar width and date | All twelve tetrahedron directions reached one by launch | All twenty directions including Z reached one by launch | Returns taking more than one receipt, tetrahedron |
|---|---:|---:|---:|
| 3, (1,1) | 25 | 34 | 317 of 702 |
| 3, (1,2) | 39 | 39 | 320 of 694 |
| 5, (1,1) | 34 | 36 | 397 of 827 |
| 5, (1,2) | 15 | 29 | 409 of 801 |

### What could the first 24 launches predict?

Allow arbitrary positive local tick conversions and a fixed delay associated with issuing and answering at each observer. Under stationary, reciprocal propagation the hypothesized time for a measurement is

$$t_i T_{ij}=s_i+2d_{ij}/c+h_j.$$

Here the observed reading is the local tick count, and the travel term is the same in both directions. Sum these equations around a triangle and subtract the sum in the opposite direction. All endpoint delays and all travel terms cancel. When the four comparisons involving W take one receipt and the reverse direction between its neighbours takes one, the fifth one-receipt reading predicts the sixth. All five missing one-receipt returns occurred at launches 25, 25, 39, 25 and 34 in the order reported by the [reader](read.py). The differing short-run minima were a finite search effect. This result concerns the shortest *count* on these source trains.

### Does that count measure the work ranges?

Once every minimum equals one, the reciprocal equations above require lengths to have the form $d_{ij}=x_i+x_j$ for some station constants. Consequently the three ways to pair up four observers must give the same sum of two lengths. This test allows a different clock conversion and arbitrary constant issuing and answering delays at every station.

On the narrow patch at date (1,1), use W, its first two neighbours and Z. The three sums of the independently measured work lengths are 1.904586, 1.790809 and 2.056449. If every length had error at most ε, the largest and smallest pair sums could differ by at most 4ε. On this quartet at least one length must change by 0.06640 work units to fit the echo minima. The corresponding lower bounds at narrow (1,2), wide (1,1) and wide (1,2) are 0.06373, 0.06781 and 0.06808. The four W landmarks alone also violate the equality on every cut. The reader checks the square roots by rational enclosures.

A constant endpoint correction cannot turn this minimum receipt count into the work ruler. Different freely traveling signals, separate traffic that dates the interior of a flight, or an independent clock calibration can give other range measurements. The results use no clock outside the participants. [Clock marks during a reply](../crossed/README.md)

Run `python3 -ISB read.py` to check the [continued signed books](books.json.gz) and the original 24 shots. Run `python3 -IB acquire.py` in the simulator environment for native reacquisition. [Plan fixed before the extension](PLAN.md)
