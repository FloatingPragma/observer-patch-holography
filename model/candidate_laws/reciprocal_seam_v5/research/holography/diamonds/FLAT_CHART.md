# Two reports that no flat light-cone chart orders exactly

[Use](README.md) · [Rational bounds](../../../base/ranges.py) · [Checks](test_order.py)

Take four receivers: observer 0, C, at 1597151118, N₁ at 1597151106, N₃ at 1597151113 and B at 1565594273. Each starts counting at its own home record. A receipt gives an initial load and its origin.

| Home event | C | N₁ | N₃ | B |
|---|---:|---:|---:|---:|
| R at 1548243015 | 2939 | 2938 | 2938 | 6665 |
| S at 1451666023 | 2938 | 2937 | 2939 | 6556 |

At the same N₃ record 2938, R has reached N₃ before C while S has reached C before N₃.

**Claim.** In a spatially flat description with a nondecreasing scale factor and equal proper steps per record at C, no placement of these receivers and home events has light cones that reproduce every recorded relation and no other. The other clocks may run at any positive rate. The claim concerns exact decoding of these records. It leaves the expansion of the reconstructed world undecided.

By the [receipt-shell theorem](../../../../../../Lean/Geometry/ObserverReceiptShells.lean) record i of one receiver precedes record j of another exactly when j − i reaches their measured threshold. C and B have D = 3728, and each N is one count from C and D − 1 from B.

## Two long clock comparisons

Use conformal time with unit signal speed. Equal proper steps at C and a nondecreasing scale give nonincreasing conformal steps c_j = T(j) − T(j−1). Put C at the origin, its home event at time zero and B at D e with a unit vector e.

* B(3727) is incomparable with C(0) and C(7454), so T(7454) < 7456.
* C(6496) precedes B(10224), which precedes C(13952), so T(13952) − T(6496) ≥ 7456.

The second interval has mean step at least one. Its first 958 steps then sum to at least 958, every earlier step is at least one, and T(6496) < 6498. For 2000 ≤ j ≤ 6496

    1 ≤ c_j < 1 + 2/j ≤ 1.001 = M.

## Two directions

Let a home event lie at r f with a unit vector f, at time t and distance s from B, with arrival indices a at C and b at B. It is incomparable with C(0), so t < r, and T(a−1) < t + r ≤ T(a). C(b−1−D) precedes B(b−1), which lacks the home event. Therefore

    0 ≤ D − (s−r) < T(a) − T(b−1−D) ≤ M (a−b+1+D),
    ‖e+f‖² = [D−(s−r)] [2r+D+(s−r)] / (D r) < 2M (a−b+1+D) [1/D + 2/(a−1)].

The last spans are 3 and 111 counts. Thus ‖e+f_R‖ < .076. Write f_S = −λe + w with w perpendicular to e. Then 0 ≤ 1−λ < .1055 and ‖w‖ < .448.

Put n = 2938. Let u, v be the positions of N₁ and N₃ with lengths P, Q. Let α be the time of N₁(n−1) minus T(n−1) and β the time of N₃(n) minus T(n). Adjacent records of C bracket both, so P, Q ≤ M, α ≤ c_n − P and β ≥ Q − c_n. N₁(n−1) precedes B(n−1+D−1), which is incomparable with C(n−1), so e·u > α. R precedes N₃(n) and misses C(n), so e·v < β + .076 Q. S misses N₃(n) and reaches N₁(n−1), so its path to v exceeds that to u by more than c_n + β − α. Resolving the perpendicular part, with a correction below .001, gives

    c_n + β − α < λ(e·v − e·u) + .448(P+Q) + .001,
    1 ≤ c_n < .106(2M−P−Q) + .076 Q + .448(P+Q) + .001 ≤ .972 M + .001 < .974.

This contradiction holds in every spatial dimension. `ranges.bounds` evaluates each step with rational numbers.

## One extra relation is enough

A supplied placement of all seven receivers and both home events in three dimensions keeps every recorded relation and adds one: S reaches N₃ at record 2938, one count before its actual receipt. The same placement works for a static scale and for a scale exp(hτ) with 0 ≤ h ≤ 5 × 10⁻¹¹ per count. `ranges.control` checks these margins. The example infers no expansion rate.
