# What does separating the positive nine cost on the duration meter?

**Every independent division costs more than 3.302 in one sweep and more than 4.145 in the stationary mean.** The same two [joined lines](mobile_charge.md) cost 3.123962 and 3.204911 in the stationary comparison. These numbers omit the same parked link on both sides. Including it adds 1/3 to every result. The comparison changes which exchanges are available. It estimates neither the work needed to pull the groups apart nor their rest masses.

[All twelve allocations](positive_split.json) · [Calculation](positive_split.py) · [Separate visit checks](test_positive_split.py) · [Neutral nine](../row_13/mobile_nine.md)

## The observers and the split

Use holders 1557806147 through 1557806862 along the ten-seat path, with holder 1557806145 immediately to their left. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contacts and priorities. This is a simulated comparison on fresh launches, with parked faces, held lower at the left, zero exterior and the four matched continuing counts A through D including waits.

Inside the ten seats place six positives, one lower L, two uppers U and one vacancy V. Leave out the exchange at one fixed division throughout and retain its electric wait. Use the original four appointments, with left endpoints A (6,2), B (7,1,5), C (4,8,0), D (3) numbered from zero. Each side has three positives in its alternating colour determinant. Allow arbitrary placements within these constraints. All divisions occur by assigning 0 or 1 lower, 0 through 2 uppers and 0 or 1 vacancy to the left, with the rest on the right. The receipt's left_LUV gives these counts in order.

Each holder reports the outward field in thirds. The first seat receives −3 from the parked lower. On either side add the ordered charges to the incoming field. If the left side includes l lowers, the dividing field is −3l and the final field is zero. Charge each outgoing cut to its left holder, including the dividing cut **once** at each visit. The separate parked link costs 4 × 9/108.

On separate copies stopped before each visit, measure every squared cut divided by 108 and add π/2 times each active odd exchange probability. A swap of two positives acts by −1 inside one determinant. Any other active contact uses the actual swap with its field change. Sum the four means for a sweep. The [stationary comparison](../row_13/steady_floor.md) reads this same price on the repeating sweep lines. On an arbitrary input it equals the limit of successive sweep means.

## Independent minima

Each column minimizes its own reading. A through D identify the first of four consecutive visits.

| Division | A | B | C | D | Stationary |
|---|---:|---:|---:|---:|---:|
| 3 + 7 | 4.588648 | 4.560174 | 4.504299 | 4.528287 | 4.869371 |
| 4 + 6 | 3.507268 | 3.713245 | 3.681555 | 3.476722 | 4.269234 |
| 5 + 5 | 3.302630 | 3.504710 | 3.423307 | 3.313233 | 4.145221 |
| 6 + 4 | 3.521563 | 3.862007 | 3.795164 | 3.496615 | 4.372740 |
| 7 + 3 | 5.503869 | 5.572535 | 5.438597 | 5.438265 | 6.192923 |

Every minimum across cuts occurs at 5 + 5 with the lower on the right. The left neutral pair can be UU or UV. The floor is attainable even in the same uniform vacancy order used for the joined trial. Start from the UU left and V right minimizing vectors. Retain their amplitudes, placing the vacancy equally and coherently at any of the three neutral slots. Each neutral pair swap preserves the uniform sum. Every other exchange simply relabels the slots, and the field ignores that relabelling. The [test](test_positive_split.py) checks this map for all four windows and the sweep.

A direct sign control also distinguishes these fragments. At every delay the first two positive ranks on the path belong to the left determinant. They return odd with certainty, so the three even tags cannot all pass. The [joined release](mobile_charge.md) tests those tags separately.

## Why the bounds cover coherent inputs

Within a half let U be a sweep, D its price operator and H the sum of prices before a selected offset, all expressed at the common sweep start. The four-count window beginning at the offset costs D−H+U†HU, since the skipped visits are added back one sweep later. Their difference cancels in the stationary average. Take the smallest eigenvalue of each window and the smallest diagonal of D in the sweep basis. No degeneracy was found within any nontrivial half. The two sides add at each visit and in every finite average, even on entangled inputs. Coincident product phases cannot lower the limit. Different inventory allocations at a fixed cut are invariant orthogonal blocks. A classical choice of which exchange to omit also respects the bounds.

The receipt gives prices and minimum phase chords in billionths. The tests check all 24 half calculations against direct [native contacts](../../research/common_source/motion.py) on a coherent probe per half. Assume assembled sweep and price operators accurate within 10⁻¹⁰ in operator norm. The numerical sweep basis has residual and orthogonality defect below 3 × 10⁻¹² in Frobenius norm. Each column therefore has residual below 1.1 × 10⁻¹⁰ against the exact unitary. Its approximate eigenvalue has an exact neighbour within that distance. Distinct approximate lines have chord distance above .000068, giving distinct neighbours covering the spectrum. The norm outside the corresponding exact line is below .0000017 by division by the remaining gap. With price norm below 16 the mean error is below 2 × 16 × .0000017 plus the assembly and normalization allowances. Use .0001 per half for both comparisons, including rounding. Experimental calibration of the means would require its own errors.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_positive_split"
~~~
