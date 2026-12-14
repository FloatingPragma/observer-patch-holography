# Two sharp launches detect the order of a modified sweep

**The five holders can exclude every sufficiently small nonzero change of the seven angles from the commuting family by reading just the final position of one colour.** There is a unique direction invisible to first order. Two of the same readings separate it at second order.

[Calibration](folded_action.md) · [Settings and launch receipt](folded_action.json) · [Native and analytical checks](test_folded_positions.py)

## 2a · What to compare

Use the Level 4 path 291–290–481–483–480, indexed 0 through 4. The receipt pins the chart and manifest. In a common basis prepare 11211 or 11112, so colour 2 starts at 481 or 480. Leave all contacts unobserved through the trial. At the end each holder reports whether it has colour 2. Keep all outcomes. Repeat on fresh copies.

Compare an ordinary A,B sweep F with a **supplied variation** G(α). Apply one of each in either order. In chronological order the seven slots of G have

    link number               4    3    2    1    2    3    4
    baseline odd angle        0   π/2   0   π/2  π/2   0   π/2
    angle increment           α₁   α₂   α₃   α₄   α₅   α₆   α₇

Link k joins sites k−1,k. F=G(0) up to the common electric phase. The test checks this against the registered four contacts on every possible launch site. An inserted slot with zero angle is the identity. Nonzero changes are experimental controls. No equality of physical durations for the two kinds of sweep is needed.

Let pᵢⱼ be the rate for arrival at i from j with G **second**, less that with G first. For w=(2,1,2,3,1,2,2) and the example α=.1w, the predicted raw rates are

| Read colour 2 | G second | G first |
|---|---:|---:|
| At 483 from 481 | .1193626981 | .1187356725 |
| At 480 from 480 | .1110688341 | .1089925379 |

All four rates are 1/8 at zero. At this setting p₃₂−p₄₄ is below −.001449. Errors of .0003 per raw probability preserve the sign, assuming exact preparation and angles. This example is a direct prediction for the specified controls. The local isolation proof below gives no uniform experimental margin down to zero.

## Why a curved path of changes also fails

On the five possible positions write d=eₖ−eₖ₋₁. A slot of angle θ gives I+(exp(−iθ)−1)ddᵀ/2. Thus pᵢⱼ=|(GF)ᵢⱼ|²−|(FG)ᵢⱼ|². The [test](test_folded_positions.py) differentiates the ordered products and the probabilities directly. At zero the entries and derivatives are dyadic. The determinant uses integer arithmetic after multiplying each gradient row by 64.

* The six rows (0,2), (1,2), (2,2), (3,2), (1,4), (2,4) have determinant 2⁻¹⁹ on the first six angle columns before scaling. Every gradient annihilates w.
* The gradients of p₃₂ and p₄₄ are both (−8,8,0,0,0,4,0)/64. Their second derivatives along w are 24/64 and 40/64 respectively. Their difference at tw is therefore −t²/8+O(t³).

Suppose distinct changes giving all seven zero differences approached zero. A subsequence of their unit directions would converge. By the six linear tests the limit must be ±w/‖w‖. Divide the last difference by the squared norm of the changes. Its linear term vanishes identically and the limit is −1/(8‖w‖²), a contradiction. This requires no smooth parameterization of the competing changes.

## 2b · Scope

Commutation even up to phase would make both orders indistinguishable. This excludes that possibility locally for this fixed sequence of seven exchange angles. The conserved first derivative remains valid. Other gates, other orders, distant changes, and a physical identification of the derivative with energy under a proper-time change are separate questions.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_folded_positions"
~~~
