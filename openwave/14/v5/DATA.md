# OW-14 v5 · Offline replay of the charge experiment

**HOLD · Local Partial · Expected ⚠️ for the central and intermediate charge readings.** From the repository root use Python 3.10 or later with its standard library.

~~~sh
python3 -I -B openwave/14/v5/headline.py
python3 -I -B openwave/14/v5/test_headline.py
~~~

[Replay](headline.py) · [Controls](test_headline.py) · [Two timed runs](RECEIPT.json) · [Scientific review](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_14/REVIEW.md)

The six inputs total 126,926 bytes. The program checks their digests and runs offline. The first five are byte copies. The last supplies the complex launch coefficients in a small independent basis.

| File | Source and role |
|---|---|
| [manifest](data/manifest.json) | [Level 202 run](../../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/manifest.json), radius 13,952, seed 2026120202, shot 0 |
| [guide](data/guide.json) | [Ten origins](../../../model/candidate_laws/reciprocal_seam_v5/openwave/baryons/guide.json), initial loads, seven arrival records per origin and contact ranks |
| [ruler](data/ruler.json) | [Separate pilot releases](../../../model/candidate_laws/reciprocal_seam_v5/openwave/baryons/GUIDE.md) on the nine, ten and shortcut |
| [nine_meter](data/nine_meter.json) | [Earlier numerical calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam_v4/openwave/row_15/nine_meter.md), used for the preparation recipe and duration comparison |
| [profile](data/profile.json) | [V5 follow-up](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_14/README.md), terminal means and joint probabilities in billionths |
| [launches](data/launches.json) | Two selected vectors obtained from the full stationary-line calculation below |

## What the replay can test

**2b · Ranges.** The [seven receivers](../../../model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/README.md) agree on the origin names. The program decodes local counts from the ten compact records. Four pairs share all seven counts. For the held nine, subtract the earliest count in the sample at each receiver. These 63 predicted shell numbers agree with half the absolute difference between the two separately measured end delays. The program recalculates all 36 pilot comparisons using one moving lower among positives, its electric trail and a mirror question at first arrival. It keeps joint weights without renormalizing and compares against a silent mirror. The direct chord from 1 to 6 costs one additional sender visit against five along the guide. Transfer to the material trial assumes the same isolation and visit units. Checking the published join identifier here does not rehash the full archive.

**2a · Charge.** Supply two of each single label and zero exterior, with the tenth holder parked after the primary. The v5 equal-load rule leaves every launch component unchanged with identical public reports. Retain the fields coherently. The replay checks the first-contact alternative for the vacancy control. The complete v5 primary replay for that alternative is in [the research calculation](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_14/profile.py).

The replay uses 252 charge layouts per preparation. Use positive ranks 0–5. For each pair 12, 13, 14, 23, 24 form the alternating triple containing rank 0 and that pair, times the alternating triple on its complement. Use ascending ranks in each triple and divide the product of permutation signs by six. The five columns have a nontrivial Gram matrix. The replay constructs that matrix and verifies all five adjacent swaps on all 90 colour words by integer arithmetic. The 252 rows follow lexicographic order of labels with positives represented by 1, upper by 4 and lower by 5. Each of the five complex entries per row stores its real and imaginary parts in units of 10⁻¹⁴.

To reconstruct those coefficients from the repository with project dependencies, use the following recipe. Compare up to one overall phase per arm and numerical roundoff.

~~~python
from model.candidate_laws.reciprocal_seam_v4.openwave.row_15 import nine_meter as m
import numpy as np

g = m.guide(False)
basis = m.determinants(g)[:, [0, 1, 2, 4, 5]]
for held in (4, 5):
    vector = m.bank(held)[0]
    block = vector.reshape(-1, 5)[g.data[0][:, 9] == held]
    a = next(z for z in block.ravel() if abs(z) > 0.001)
    coeff = np.linalg.solve(basis, (block * (a.conjugate() / abs(a))).T).T
    rows = np.rint(10**14 * np.stack([coeff.real, coeff.imag], axis=2))
~~~

The offline program independently advances these inputs with scalar two-order rotations, carrying all idle electric phases. It checks the outward flux differences, all five shell means, the opposite duration and phase orderings and one-period repetition. It also runs the unread left and right sign controls, keeping both branches. The ordinary 26 bins at count two predict the right-sign readings at count three. A changed registration, perturbed coefficient or altered mirror date breaks the comparison.

## Limits

The replay checks stored terminal values to 2 × 10⁻⁹, pilot contrasts to 10⁻¹² and joint hit rates to 10⁻¹⁰ relative. These are arithmetic tolerances. The test propagates a separate hypothetical probability error of .00005. No shot count is asserted. Exact persistence uses the [spectral assumptions](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam_v4/openwave/row_15/nine_meter.md#numerical-scope) and one update per cut per period. The bounded replay does not rediagonalize the full spectrum. Including the nearest neighbours reverses the neutral central sign, the outer rim is positive, and the comparison supplies no physical mass ordering.
