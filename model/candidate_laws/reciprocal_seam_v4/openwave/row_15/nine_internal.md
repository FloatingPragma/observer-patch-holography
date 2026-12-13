# Can the nine holders read their own beat without opening the last link?

**One holder reads both internal beat angles. They have opposite signs on the short arc.** Both duration gaps are positive. No common multiplier of magnitude at most 200 converts both gaps to these angles, even with independent energy zeros and whole turns. The same local reading predicts a second holder’s charge frequencies after 52 counts.

[Calculation](nine_internal.py) · [Rates in billionths](nine_internal.json) · [Checks](test_nine_internal.py) · [Charge after reconnecting](nine_native.md)

## Comparing two lines of the same charge

Use the [signed ten](../row_13/steady_pair.md#what-the-holders-do) from 1557806147 through 1557806862 on Level 202 radius 7,904. Release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac, supplies the wiring. On simulated copies use zero exterior, parked faces and the [four-count schedule](nine_meter.py) with exchange 8 parked and every electric wait retained. Each holder counts its own continuing records including waits from the matched release before A.

Hold an upper at the tenth holder for N or a lower for P. The nine accordingly carry charge 0 or +1. Within each signed sector prepare the two lines of lowest stationary duration cost, labelled 0 and 1. These choices and their coherent preparations are supplied. No charge crosses to the tenth holder, even at readout. Any scalar price for that companion, the constant boundary field or the sector itself cancels from both internal differences.

On separate releases launch the two lines individually, then equal-amplitude combinations with coefficient z = 1, −1, i, −i on line 1. Fix the phase origin to maximize holder 1557806464’s positive rate at launch. This is a setting choice made after inspecting the contrasts. Keep its reference stable across copies. The phase origin cancels below. The sign of the quarter turn must be calibrated consistently across sectors. At n complete sweeps that holder simply records positive or other. Write p_z(n) for its positive frequency per attempt and form

    Z(n) = p₁(n)−p₋₁(n) + i[pᵢ(n)−p₋ᵢ(n)].

If the two multipliers are exp(−iqⱼ), the interference term in p_z is Re[z M exp(−inΔq)] with M the cross element of the positive question and Δq = q₁−q₀. Thus Z(n) = 2 conjugate(M) exp(inΔq). Read Δq from the argument of Z(1)/Z(0). No absolute phase arm, comparison between N and P amplitudes or colour-sector reference enters this reading. An incoherent equal mixture of the single-line trials has zero contrast.

The [duration detector](../row_13/protected_split.md#what-the-holders-compare) on fresh copies of each individual line reads the four pre-visit electric and odd contributions. Use scale 32, with unused probability counted as misses. Multiply the difference of the two yes rates by 32 to obtain d in radians per sweep.

| Nine | Positive contrast at zero, Re Z(0) | Beat Δq, radians per sweep | Duration gap d | Lower rate at count 52 for z = 1 |
|---|---:|---:|---:|---:|
| N | .284952 | −.227230 | .357200 | .424385 |
| P | .263867 | +.902537 | 1.023589 | .223747 |

**Held comparison.** At holder 1557804672 ask lower or other. Measure its own four rates at launch only. Set B to the mean of the first two rates and form Z′(0) as before. Predict all four rates at sweep n as

    B + Re[conjugate(z) Z′(0) exp(inΔq)]/2.

The direct [priority-gate evolution](../../research/common_source/motion.py) at n = 1 and 13 agrees within 10⁻⁸. Substituting d for Δq instead misses the first holder's complex contrast at n = 1 by over .031 on each preparation. The experiment tests a finite observer clock within each assigned charge, without a premise that either preparation is a baryon at rest.

## Calibration and a common change of clock

The [sweep residual test](../row_13/steady_floor.md#counting-the-lines-and-numerical-scope) applies separately to both 1,260-dimensional signed sectors. For each trial line the residual plus 1.1 × 10⁻¹⁰ divided by its nearest phase chord is below .005 and below 6 × 10⁻⁸ on the selected two. Under that operator allowance each selected column is within 9 × 10⁻⁸ in norm of its exact line up to phase. The price norm is below 21. Subtracting 70 times the ratio plus 10⁻⁸ for evaluation from every other price leaves it over .06 above the computed second price. The first two prices differ by over .3. Selection assumes the registered contacts and this calibration.

At absolute error 10⁻⁵ per charge frequency including preparation, phase settings and rounding, the complex contrast error is at most 2√2 × 10⁻⁵. Both measured positive contrasts exceed .263 in magnitude at n = 0,1. Thus the angle error is below 2 asin(2√2 × 10⁻⁵/.263) < .00022. Since |Z′(0)|/2 < .088, even at n = 13 the lower rate prediction and observation can be compared to .00029, allowing (2+√2) × 10⁻⁵ for rate errors and .088 × 13 × .00022 for phase. At absolute error 10⁻⁶ per price yes rate including calibration, allow .0001 per d. These are required precisions for simulated frequencies.

Let a,b be the two measured d and x,y the measured Δq in table order. For any common multiplier λ and integers i,j the larger absolute phase mismatch is at least

    |b(x+2πi) − a(y+2πj)| / (a+b).

This follows by cancelling λ between the two residuals. For |λ| ≤ 200, any mismatch below .04 on both nominal readings requires |i| ≤ 12 and |j| ≤ 34. The [integer check](test_nine_internal.py) allows rounding to billionths and finds a lower bound above .035024 at the minimizing turns (−2,−6). Subtracting 200 × .0001 + .00022 still leaves **over .0148 radians per sweep** on one sector. A multiplier 228.01 with turns (13,37) would be compatible with shifts of the two measured duration gaps within .0001. The finite exclusion applies to a common linear conversion of the duration response. Other clocks and the two absolute rest energies remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.nine_internal"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_internal"
~~~
