# Central charge and the sign of work after release

**The two groups of trials have the same middle charge −e/3. Yet the central holder reads a mean charge more than .07 e higher when the rightward stroke costs work than when it returns work.** This holds for every matched mixture or superposition on the two original N lines. Sorting the trials requires the outer groups' reports.

[Joint frequencies and exact certificate](position_work.json) · [Calculation](position_work.py) · [Controls](test_position_work.py)

## 2a · What gets compared

Reuse [the freely released N preparations](../row_13/tagged_open.md) on the extended guide. These are simulated follow-ups on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The upper companion stays parked. Count twelve continuing records including waits through E with no intervening measurement.

Keep the [joint tag J](../row_13/gap_gradient.md). Observers 1557804672 and 1557806848 report vacancies at 448 and 452. Each ordered triple holds one weak member and two positives with even exchange sign. The minority triple has charge +2e/3. Compare trials where it is first (1) or last (3). In either case the middle triple occupies 449–451 with two positives and one lower. Observer 1557804352 at 450 is at the median occupied rank. This centre uses position alone.

For each order i, Fᵢ counts J with that order per launch and Cᵢ counts the same event **and** a lower at 450 per launch. The remaining trials including failures stay in both denominators. Read the charge via the difference of the two adjacent fluxes in the registered units. The conditional mean in units of e is

    qᵢ = (Fᵢ − 4 Cᵢ) / (3 Fᵢ).

The other two positions together carry −1/3 − qᵢ. The [two fringe settings](../row_13/gap_fringe.md) give a separate check. Their acceptances sum to Fᵢ + Cᵢ since either accepts the centre. These rates stay fixed through F and G. When both fringes are visible the sum of their signed rates is 8/108 radians per record in both orders. For the last order, project the left response onto Y and the right onto X at E. Applying the [two-line lower bound](../row_13/gap_fringe.md#visibility-and-limits) to the recorded pilots gives minima above .00000360 and .00000157 respectively before a .00000004 allowance. The phase preserves the modulus at the next two stops. The charge comparison itself uses frequencies only.

On work copies use the reversible spread by ten and shift by nine in the [stroke receipt](../row_13/gap_gradient.json). The pre-stroke reports commute with the work questions pulled back after restoration. The two gap fields in thirds are (2,1) or (−1,−2). The **second stroke alone** costs nine times the difference of their squares divided by 108, in radians per continuing record.

| Minority | Shift cost | q on line 0 | q on line 1 | Uniform comparison |
|---|---:|---:|---:|---:|
| First | +.25 | .201647 | .228695 | q₁ > .131 |
| Last | −.25 | −.000859 | .062944 | q₃ < .131 |

Holding the lower at 450 on every accepted trial would give −1 in both rows. Here its position is allowed to vary. Reassigning first and last labels independently of the centre within the pooled sample preserves both marginal histograms and erases the contrast. This is an association within a release, with no causal inference about a later stroke changing the earlier report.

## Why the difference exceeds .07

For each of F₁, C₁, F₃, C₃ use the four joint rates a,b,x,y on lines 0 and 1 and their normalized sums with relative 1 or i. They give a two-by-two Hermitian matrix with diagonal a,b and upper entry x−h−i(y−h), h=(a+b)/2. The ratio is taken **after** these rates are evaluated on the chosen launch. Interpolating the conditional means would be incorrect.

Write A ⊙ B = (A ⊗ B + B ⊗ A)/2. The exact rational check on the recorded trillionths finds all four leading principal minors positive after subtracting 2 × 10⁻⁹ times the identity from

    (4/3)(F₁ ⊙ C₃ − C₁ ⊙ F₃) − .07 F₁ ⊙ F₃.

On independent repeats of the same input the expectation is F₁ F₃ (q₁ − q₃ − .07). This proof uses ordinary products of frequencies. No joint two-copy instrument is needed. Separate matrix checks put F₁ above .000200 and F₃ above .000044 before error and the signed margins about .131 times their frequencies above 2 × 10⁻⁷. The thresholds were chosen after examining these predictions.

**Resolution.** Allow 10⁻⁸ numerical error per input rate as in the stroke calculation. Reconstructing each matrix costs at most four times that by the row sum bound. With another 10⁻⁸ absolute error per directly measured joint frequency, including preparation, detector and counting, set u = 5 × 10⁻⁸. Upper bounds on F₁, F₃, C₁, C₃ are .00426, .00523, .00036, .00127 before errors. Thus the product error is at most

    (4/3)u(.01112 + 2u) + .07u(.00949 + u) < 8 × 10⁻¹⁰.

If the additional allowance instead applies to every calibration pilot, use u = 8 × 10⁻⁸. The product bound then stays below 1.25 × 10⁻⁹. Each signed single-order margin changes by less than 2 × 10⁻⁷. These are required accuracies. No finite experimental sample is assumed to achieve them.

**Scope.** The [OW-04 persistence test](../row_04/SCOPE.md) tracks one equal-charge disturbance with its own clock and local sign calibration. The present tags track ordered groups with supplied sign comparisons and different electric fields. They do not inherit that persistence theorem. This OW-14 profile distinguishes correlations in a separated preparation. It supplies neither a free isolated charge radius nor a mass ordering. Reversal restores the stroke price and any common energy offset cancels. A minimum breakup payment and the two absolute OW-15 rest energies remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -m "$m.position_work"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_position_work"
~~~
