# Can the two ends predict the opening work separately?

**Yes.** The first outward contact on each flank gives a transfer frequency and an exchange sign on separate copies. Together they predict **+1/3 on N and −2/3 on P** in radians per continuing record for the [18-place widening](fragment_work.md). The observers can use just the near placement. They need no coherent comparison between placements.

[Predicted rates](flank_work.json) · [Calculation](flank_work.py) · [Native checks](test_flank_work.py)

## 2a · Two terminal contacts

Use the [same released nine](fragment_work.md#2a--two-placements-of-the-released-nine) and paid slot staging after G14, with both original low lines and their mixtures or superpositions. These are simulated follow-ups on the same Level 202 path and manifest. Count continuing records including waits from the matched restart before A. End each fresh trial at the indicated contact, with no earlier measurement.

| End | Near observers | Stop | Electric change in thirds when a positive leaves |
|---|---|---|---|
| Right | 1557804688 and 1557804691 | B2 on 412–413 | 0 → −1 on both |
| Left | 1557804796 and 1557804785 | C3 on 391–392 | 0 → 1 on N, −3 → −2 on P |

The outer site must be vacant immediately before its first turn with the group. A **total** of +1 in thirds on this pair therefore selects one positive and a vacancy. Let F be its frequency. Record H for this answer and a positive on the outer site. On separate copies record O for the total and **odd exchange sign including the electric write**. Measure the total without revealing the order. Count misses as zero. This needs a supplied local sign analyser with its phase and work reference. A copy of the outgoing order before the sign, even unread, leaves H unchanged and makes O = F/2.

For exchange coefficient g and signed half price change d, the [contact comparison](../row_15/contact_work.md#what-to-read-at-the-third-count) gives

    r = d/g = (F/2 − O)/H,       H/F = sin²(g√(1+r²))/(1+r²).

Indeed, on this two-order block the exchange contribution starts at g and ends at 2g O/F. The electric gain is 2d H/F. Conservation during this one visit gives the ratio, including its sign. The input order is fixed on success regardless of spectator correlations. The sign needs no frequency branch. For the magnitude in radians take g from the [separate star calibration](../row_26/contact_transfer.md), or check it locally as asin√((1+r²)H/F)/√(1+r²) on the same short branch.

## 1 · Why two contacts suffice

Allow any one common oriented link price V(E). Write e₀,…,e₃ for the fields before, between and after the three [flagged groups](fragment_work.md). Their charges in thirds are (−1,2,−1) on N and (2,−1,2) on P. Thus **e₀+1 = e₂ and e₃−1 = e₁** on both, including a common shift of the background. Each gap grows by 18 and the exterior lengths each shrink by 18. The [matched active turns](fragment_work.md#1--the-full-generator-comparison) cancel the exchange contribution through eight visits. The wide minus near price in radians per visit is

    18 [V(e₂)−V(e₀) + V(e₁)−V(e₃)] = 36g (r_left + r_right).

This identity requires no evenness or quadratic shape of V. A common affine addition to V cancels. One detuning alone cannot give the sum for an arbitrary V, since it compares two values and the sum has at least three distinct arguments with nonzero coefficients. With the registered V(E) = E²/108, the right and N-left contacts give H/F = .49999627 and O/F = .49705271. P-left gives .49990680 and .51473382. The inferred prices agree with the independent **+36 and −72 rung** cut calculation. Copying the outgoing order before the odd reading would instead predict zero from both ends.

## Visibility and limits

The outer detunings hold on **all trials** since the exterior fields are fixed. Either placement suffices. On each of the four contacts F exceeds .465 and H exceeds .232 for every input on its two lines. The optional joint test also requires the three member counts, charges and even signs. These commute with each outward comparison and are preserved through these visits. Even on this restriction F exceeds .00109 and H exceeds .00054 per original attempt. Only the tagged widening is being priced.

The [four input rates](release_gap.md) retain the E12 amplitudes with both electric waits to G14. In the original slot indices only 445–446 at A and 444–445 at B can affect the left eligibility, and only 454–455 at A the right. Staging adds only constant prices at fixed block charges, which do not interfere in these readings. Allow 10⁻⁸ numerical error per probe, hence 4 × 10⁻⁸ on each reconstructed form. For the all-trial test absolute errors ε on each raw frequency cost at most 1.53ε/(.232−ε) on each r. With ε = 10⁻⁵ and g known within .0002 the combined error is below half a rung. These are required tolerances.

**Why the shared price matters.** Both endpoints of link 420–421 stay empty through visit eight. A calibration rival multiplying only that link's quadratic price by twenty would add a constant within each block-charge sector. It leaves these local probabilities unchanged yet changes the opening readings to **+55 and +4 rungs**. A direct comparison of the placements, or a charged probe across that link, could expose it. Uniform pricing is part of the registered law. This test infers a stored-field difference under that law. It leaves the cost of staging, the threshold for free escape and a common rest-energy reference open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.flank_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_flank_work"
~~~
