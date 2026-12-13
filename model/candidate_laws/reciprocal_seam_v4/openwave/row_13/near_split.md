# Can the fragments’ price be checked with means alone?

**Yes.** Two coherent preparations each pass the original split test again with probability at least 99.0099%. On at least one, any conserved price on the joined guide differs in mean from the calibrated fragment price by **more than .00277 radians per sweep**. A second comparison keeps only separated fragments and checks whether recording the separation changes the price.

[Calibration and frequency proof](fragment_meter.md) · [Joint rates](fragment_meter.json) · [Numerical checks](test_near_split.py) · [The six signed launches](escape.md#one-launch-and-one-release)

## The holders and the two preparations

Use the same twelve holders 1557806156 through 1557806862 on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies wiring and priorities. These are simulated follow-ups with parked faces, zero exterior and four matched continuing counts per sweep, including waits. At count 20 on fresh copies ask the [complete split question](escape.md#the-price-that-the-observers-can-certify) P. Keep every alternative within yes coherent, including the colours and electric writes.

Write p for success and ρ for the normalized preparation on success. Use U for a joined sweep, V for a sweep without exchange between 1557804864 and 1557804352, and F for the sum of the independently calibrated duration readings on the two halves. Allow any Hermitian extension F′ satisfying **F′y = Fy** on the support of ρ. Equality of means there alone is insufficient. From the [original-attempt frequency bound](fragment_meter.md#precision-and-limits),

    p > .000037,    r = −Im tr(ρ [F′,U]) = L/p > .028.

This covers mixtures and coherent combinations of the six launches. A mixture is reweighted by its split probabilities. All estimates below use the same calibrated quadrature.

Set T = (U+U†)/2. On separate copies compare the two signs of a further successful filter

    K± = (I ± i a T)/(1+a),    a > 0,
    d = 1 + a² tr(ρ T²),      ρ± = (I ± i a T)ρ(I ∓ i a T)/d.

A three-arm comparison uses weights 1, a/2, a/2 divided by 1+a on the matched bypass, U and V†. Prepare and recombine with the corresponding square-root weights and apply the displayed relative phases. Since the final bridge correction fixes two vacancies, U†y = V†y on passing inputs. The independent inverse comparison is a **supplied coherent analyser** on the two halves. Its cost and phase must be calibrated. No observer runs a clock backwards. Distinguishable records of the arms or independent phase offsets invalidate the filter.

The joint success rate for either sign per original attempt is p d/(1+a)². Count every miss. Comparing means after success uses the same normalization on both signs. For a pure passing y the outputs are proportional to y ± i a Ty. For a mixture the weights are further reweighted by the filter success. Since (I−P)ρ = 0 and ‖T‖ ≤ 1, the chance of failing P on a new test of either output is at most

    a² tr(ρ T²)/d ≤ a²/(1+a²).

No such retest is made on copies used to read the undisturbed price.

## The mean contrast

Let J be Hermitian and conserved under the full U on this sector. Then J commutes with T. Write ΔX = tr[X(ρ₊−ρ₋)]. Expanding gives

    ΔJ = 0,      ΔF′ = 2ia tr(ρ [F′,T])/d = 2a r/d.

This uses the whole action of F′ on the passing inputs in the cross term. Every quadratic term cancels. A reader may use F on the independent space with zero outside it. The contrast holds for every allowed extension, even when the individual means change. Thus at least one absolute mean discrepancy exceeds .028a/(1+a²). With a = .1 the joint yield exceeds 30.57 per million original attempts. The lower bound .00277 concerns **conditional means**. If ‖[J,U]‖ ≤ ε, replace .028 by .028−ε for the immediate comparison. No second moment of J is required.

The price J can be read any whole number of sweeps later if it is exactly conserved. For example applying U to the filtered outputs gives the same J comparison using the three forward alternatives U, U² and I with matched bypasses. Use eight continuing counts after the count-20 split for that implementation. This delay does **not** preserve P, F′ or the separation test below. Those readings refer to the immediate filtered outputs with the analyser supplied. A randomly delayed calibrated mean may test a proposed J on those preparations. It does not measure a price on a single undisturbed history.

## What if all tested fragments must remain separated?

Let S require the original stock counts and alternating colour triple in each half and at least one vacancy at the central two holders. Both Sy = y and SFy = Fy hold. Each term in the sum F changes at most one half, leaving the opposite central seat vacant. S allows either vacancy location and does not impose the original electric minimum.

On fresh filtered copies record just the S bit. Put s = tr(Sρ±), common to both signs because Sy = y. The unnormalized outputs on the complement are **identical**, since only the a² term survives. On the S successes the F′ mean contrast is ΔF′/s because SF′y = F′y. Measure J separately on unmarked copies and on copies with the S bit recorded but both outcomes retained. Define

* e as the larger absolute J versus F discrepancy on the two normalized S successes,
* b as the larger absolute change in J mean on recording S on either sign, counting both outcomes.

The marked J contrast differs from ΔF′ by at most 2se and from zero by at most 2b. Hence

    s e + b ≥ a r/d > .028a/(1+a²).

If SJy = Jy for every passing y, the marked J contrast is zero, so the mismatch already follows on the exactly separated probes. Commuting with S suffices. Without that condition a price matching both separated means must respond to the separation mark. This argument does not infer an exact binding threshold from a nearly separated input.

## A numerical control

Use `(N_A + i P_B)/√2`, the fourteenth probe of the [36-setting bank](fragment_meter.json). At a = .1 the two filters each pass on .000332115 of all attempts. On success the immediate P rate is .995143. The mean F contrast is .0192335 radians per sweep. With the bridge exchange withheld throughout it vanishes. Keeping S gives .000331498 per attempt and F means 10.205938 and 10.186668.

A control fitted just to these two separated means illustrates the limit. Choose J = 10.157577 I + .773215 (U−U†)/(2i), with coefficients shown rounded. This J is conserved and matches both S means at full precision. Recording S changes its contrast from zero to .0192335. The [test](test_near_split.py) keeps the norm outside the independent halves and checks the marked response independently. No physical price is inferred from this fit.

The uniform bounds inherit the earlier 10⁻¹¹ absolute tolerance per original-attempt frequency. Further errors in the filter, phase reference, normalization and measured means must be allowed separately. The result concerns the prepared post-measurement fragments and their companion. It gives no absolute mass or proof of permanent escape.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_near_split" "$p.test_fragment_meter"
~~~
