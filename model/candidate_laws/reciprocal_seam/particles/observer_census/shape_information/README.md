# What can a reading tell an observer about the formation?

Choose one of the **3,668,264 complete footprints** in Level 202, radius 7,904, once each. Hide its address, seam count and face graph. Compare two readings available to observers. Can they recover the signed structural class from these readings?

A half-unit primary reading with no third receipt occurs on **1,575,251 footprints in 32 classes**. Single-seam dipoles account for 1,456,133. For the same half-unit with both weak-Z signs there are 154 footprints in nine classes. None is a single-seam dipole. The largest class in this second bin is the extended balanced path numbered 3, with 73 cases. A record narrows the compatible structures even where it leaves several answers.

## How the records are joined

Two ends of every strict seam compare opposite primary changes in thirds of e. Count the seam once. The zero-reference quadratic meter gives \(U=\sum_s d_s^2/18\), where \(d_s\) is one such signed change in thirds, taking values −3, 0 or 3. This loses the sign and placement of each response. Whole rest energy remains undetermined. The third-observer comparison gives a second symbol D per footprint. Read all distinct booked deliveries together, keeping the five outcomes separate.

| Symbol | Agreed reading |
| --- | --- |
| no_third_receipt | No distinct third-observer receipt |
| other_axes_only | At least one delivery, all on axes other than Z |
| lower_only | Lower corrected Z present, upper absent |
| upper_only | Upper corrected Z present, lower absent |
| both | Both corrected Z signs present |

The comparison uses the recorded booking coverage. Absence of a booking leaves its outcome unknown. The indexed deliveries total 514,581. The population excludes 2,590 truncated components. These are linked formation records and booked readings. No freely propagating species, natural occurrence probability or shared clock follows from this join.

Class C is the canonical signed face-graph signature in this run. Class fixes shape S and strict seam count E. The [complete contingency table](summary.json) has 471 occupied cells. Its `columns` give the order `[u,delivery,shape,edges,class_id,count]` of every row in `cells`. Select rows compatible with the available information, then sum counts by class and divide by the selected total. A zero total gives no empirical conditional distribution. With the class hidden, the optimal single guess on this finite population is any class of largest count within the selected bin.

## How much uncertainty survives?

The empirical Shannon entropy of C is **0.547789860 bits per footprint**. Reading U alone reduces it by 0.096910703 bits, D alone by 0.003002600, and the joint record by 0.099179144, leaving **0.448610716 bits**. Five of the 30 occupied joint bins each contain only one class. Each of these five contains just one footprint. A most-frequent-class guess rises from 3,359,689 to 3,399,588 correct answers (91.59% to 92.68%). Both numbers describe the same table used to choose the guesses.

For \(R=(U,D)\), the chain rule gives \(I(C;R)=I(E;R)+I(S;R\mid E)+I(C;R\mid S,E)\). The calculation uses the observed footprint fractions as weights.

| Distinction | Bits per footprint |
| --- | ---: |
| Seam count | 0.098982681268 |
| Shape, given count | 0.000086627367 |
| Remaining signed class, given shape and count | 0.000109835236 |

Seam count accounts for 99.80% of the joint information. At fixed count the residual is **0.000196462602 bits per footprint**. These conditional averages include the dominant one-seam population, for which no class distinction remains. Inspect the [17 occupied shape and seam-count strata](shape-seams.csv) individually. Rare strata may show high empirical information with just a few entries. A zero based on a single observed class has a different explanation from a constant detector reading.

Each row in `overall`, `by_shape`, `by_seams` and `by_shape_seams` uses the population inside its filters. Null filters pool all values. Fields beginning with `h_` are entropies, `i_` are mutual informations, and `joint` denotes the two readings together. All logs are base two. Counts are exact integers. Bit values are rounded to 12 decimal places. This uncertainty concerns recorded outcomes in the specified finite population. It gives no thermodynamic entropy, microscopic multiplicity or held-out prediction.

## Reproduce and check

From this directory with Python 3.10+ and the [Collider data](https://github.com/muellerberndt/large-defect-collider/tree/d55a60a550d826468fb55a173e765a6ca22db594/docs/LSS/data/profiles) in a sibling checkout, run

```sh
python3 -B measure.py --online
```

The online option fetches only the [run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/manifest.json). Omit it for My Passport or use `--archive DIR` for a release observations directory. Set `--collider DIR` for a different Collider checkout. The default verifies both outputs. Add `--write` to regenerate them.

The [reader](measure.py) checks release `20261203-electric-seams-v1`, run manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, and the pinned [profile projection](https://github.com/muellerberndt/large-defect-collider/blob/d55a60a550d826468fb55a173e765a6ca22db594/science/electric_catalogue/profiles.py). It decodes every component ID, confirms monotonicity, first IDs and all 1,674 group counts, compares every class-by-U count with the [strict-link register](../../defect_weighing/catalogue/register.json) and checks the [catalogue](../../../openwave/flux_settling_20261203/excitation_catalogue/level202-r7904.json) for class, seam and receiver totals. The association within each joint cell relies on the reviewed projection of the signed detail shards. This analysis reuses that projection. It checks the entropy identity against the direct likelihood-ratio sum, the chain rule, and perfect, erased and independent readings with fixed marginals.
