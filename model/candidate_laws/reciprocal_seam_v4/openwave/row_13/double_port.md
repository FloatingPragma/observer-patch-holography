# What survives at every count if the receiver repeats the comparison?

**A second minus record strengthens the bound about 300-fold on the four-pass preparation.** At every completed count, more than **.00034** of its weight remains outside the entire coherent space of two neutral colour determinants. Just [one extra pass in preparation](one_filter.md) already suffices for a weaker positive bound. Neither comparison forbids a large probability of finding two fragments.

[Per-release joint frequencies](double_port.json) · [Calculation](double_port.py) · [Two native visits of the detector](test_double_port.py) · [Single comparison and exact split definition](whole_release.md)

## One detector, used twice

Use the [same twelve holders](whole_release.md#one-reading-that-survives-free-motion) from 1557806156 to 1557806862. The route and priorities come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups on fresh copies with fixed zero exterior, parked faces, all writes retained and the same four continuing records per sweep.

Let the prepared inputs move freely until any chosen completed count t. Check uniform neutral order P as before. On failure score one. On success use the calibrated bypass with phase 1.82, retain the minus branch coherently, and repeat that comparison on this very output. Score one only for **two** minus results. Count every release in the denominator. No other mark of the bypass or active arm may survive within a port.

    Z = exp(1.82 i) Uₜ,   M = (I − Z)/2,   Q = M†M = (2I − Z − Z†)/4.
    score probability = mean of I − P + P Q² P.

Indeed four visits bring the apparatus back to the same calendar origin. M is normal, so ‖M²v‖² = ⟨v|Q²|v⟩. Squaring a frequency on independent trials would give a different reading. Conjugacy of Uₜ under the next visit carries Q² along with it, and P commutes with the motion. This makes the score invariant under all preceding free counts. The second measurement happens during the terminal test, never during the free interval.

## A numerical bound for the entire split class

Use [all 7920 split columns](whole_release.md#what-counts-as-separation) V in P. Form T = QV by one forward sweep and the adjoint sweep on those columns. Each complete visit is symmetric, so reversing the order and conjugating implements the adjoint. Retain all intermediate alternatives. Test positivity of

    T†T − .0023 I.

The calculation factors the matrix in eight groups of 990 columns. Each diagonal block after the preceding subtractions has a Cholesky factor. Every off-diagonal block is recovered by triangular solution with both row and column residuals below 10⁻⁸. The total factor residual is below 8 × 10⁻⁸ in absolute row sum. The floor **.0022** allows .0001 total operator error, including matrix construction, calibration and that residual. The two origins 0 and 1 suffice by [reflection with transpose](whole_release.md#how-the-upper-bounds-were-checked). The test also propagates superpositions through both minus operations at all four origins. A split component outside P gives score one, so arbitrary neutral labels cannot evade this floor.

## What can the observers conclude?

The 36 input frequencies and integer tests allow 10⁻⁶ error per probability, including preparation and readout. Apply the [binary overlap argument](whole_release.md#from-two-frequencies-to-a-weight) with the inequality reversed. If the free score is below a and every split gives at least b, the weight outside their span exceeds sin²(asin √b − asin √a).

| Launch | Joint score | Weight outside the split span |
|---|---:|---:|
| [A](protected_split.md), no extra pass | > .0048 | Lower floor alone gives no exclusion |
| [A₁](one_filter.md), one extra pass | < .00196 | > .0000069 |
| [B](filtered_split.md), three | < .00096 | > .00025 |
| [C](filtered_split.md), four | < .000801 | > .00034 |
| [H](../row_15/clock_alias.md), high cost | .00126 to .00160 | > .000047 |

One additional pass is minimal for this particular floor test among repeated identical preparation passes on A. Nothing here selects the phase or prepares A naturally. The [blind charge experiment](../row_14/charge_anchor.md) uses releases inside C, so the C result also applies to both of its retained ensembles.

H and C can have the same one-sweep complex mean. Their two-minus probabilities are disjoint. H also clears the split test while its mean visit cost exceeds 13.312 radians on the first sweep. A surviving comparison outside the split span therefore cannot certify a low cost, localization of three bodies, a conserved binding threshold or rest mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.double_port"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_double_port"
~~~
