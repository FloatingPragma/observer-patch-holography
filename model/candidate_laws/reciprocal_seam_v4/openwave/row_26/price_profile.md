# Could one fixed clock profile give the ordered score?

**A fixed spatial pattern of contact changes fails. A changing, mirror-symmetric pattern works.** If each link reads the average of its two clocks and the six clocks accrue the same total change, at least one active pair must disagree locally. This is a test of possible clock interpretations. The experiment measures exchange prices and colour reports.

[Exact checks and two launches](test_price_profile.py) · [Signed derivative](price_reference.md) · [End reports](exterior_balance.md)

## 2a · Two launches with the same cumulative link readings

Use the same six live holders 288–291–290–481–483–480, numbered 0 through 5. Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior fixed. Use one changed colour among five identical ones. Count continuing records including waits. These are simulated follow-ups with supplied preparation and detector settings.

Take x=(1,1,−1,1,1,0)/√5 in marker order. Just before B compare B†x and B†A†x. To start at the preceding A, prepare their A† images. The inverses specify initial amplitudes only. Use [one-holder repeats](price_cycle.md) on fresh copies at each visit to infer the active odd rates p. On separate copies 288 and 480 use the [three-flag comparison](exterior_balance.md) to read the mean ordered score Q.

| Preparation | Earlier A, 12 34 | B, 01 23 45 | A, 12 34 | B, 01 23 45 | Q |
|---|---:|---:|---:|---:|---:|
| First | 4, 1 | 0, 8, 2 | 8, 0 | 4, 4, 2 | 17/20 |
| Second | 4, 1 | 4, 4, 2 | 8, 0 | 0, 8, 2 | 7/20 |

The four visit columns give **20p**. Both launches agree on every link sum and every visit sum. Thus even a signed static link weight plus an arbitrary common offset at each visit predicts zero contrast. The actual Q contrast is 1/2, equivalent to a drop of 1/864 in the unconditional match flag. An absolute flag error below 1/1728 per launch resolves this difference. The exact zero uses the calculated contact rates. With repeat errors ε allow 8ε times the sum of absolute proposed weights in their contrast.

## 1 · Which profiles are excluded?

Normalize the derivative of each active exchange exposure in units of the native visit. Subtract the blank and use the calibrated odd gap for the price unit. Require the same weights on every colour preparation. In the displayed window the only weights giving Q are

    Earlier A (0,0) if present
    B (−1/2, 1, −1/2)     A (1/2, 1/2)     B (1, 0, 1).

The [full operator equality](price_reference.md#1--keep-all-six-holders-live) gives existence. For uniqueness pull each active odd projector back through all earlier visits on the six marker columns. Their trace-product Gram determinant is 675/4096 for B,A,B and 35175/1048576 for A,B,A,B. The test checks these dyadic numbers exactly. The two B profiles are independent, so even one fixed spatial profile multiplied by arbitrary signed visit factors fails in this window.

**Longer windows.** Consider any finite future on the same alternating schedule. Allow arbitrary fixed signed link gains times a common nonnegative factor at each visit. This includes fixed endpoint averages or fixed distances with calibrated static sensitivities. On the [stationary markers](six_radii.md), compared with dephased, the outer launch changes only 01 and 45 by 1/12 each. Middle changes only 12 and 34 by 1/12 each. Inner changes only 23 by 1/6. Their Q changes are 1/12, 1/12 and 1/6. Hence **each group's cumulative weight equals one**. Reflect and average the proposed gains. This preserves Q by symmetry and makes each group's gains strictly positive. The resulting nonnegative exposures contradict the [marker test at every finite horizon](price_reference.md#why-shortening-is-necessary-on-this-schedule). This longer exclusion allows no extra visit offsets.

### Can the same visits resolve each triple separately?

Yes. Let pᵢⱼ(t) be the active odd probability immediately before visit t, starting at zero for whichever matching comes first. Keep all six holders live. For the [ordered score](pair_extension.md) of holder 290 on triple 123 the two formulas are

    A first   q₂ = p₁₂(0) − p₃₄(0) + p₂₃(1) − p₄₅(1) + p₃₄(2) + 2p₄₅(3),
    B first   q₂ = p₂₃(0) − p₀₁(0) + p₁₂(1) + 2p₀₁(2).

Reflect every site i to 5−i to get q₃ at 481 on triple 234. The A formula also follows from the [three stops](test_three_stops.py) since the A visit at 2 preserves p₃₄. Per-repeat error ε gives at most 28ε for each A score and 20ε for each B score.

For the proof write P for the odd projector and T for a native turn. With B first, the projector for the final 01 reading is B†T₁₂†P₀₁T₁₂B. Applying the [adjacent swap identity](price_cycle.md#1--why-a-cycle-measures-this-combination) gives

    2P₀₁(2) = 2T₂₃†P₁₂T₂₃ + P₀₁(0) − P₁₂(1).

Add the first three terms of the B formula to obtain the defining score. With A first, conjugating the reflected B score through A gives q₂ at A minus P₁₂ plus P₃₄ by the same identity. Thus the preceding A needs two opposite coefficients. They cancel in the mean, while the two scores generally differ.

Each coefficient multiplies an active link. Taking it as the derivative of the corresponding exchange exposure gives the score as the [action derivative](price_reference.md#1--keep-all-six-holders-live) divided by 2g. This keeps electric terms fixed and uses the same exponential interpolation. The test checks the product rule on all 729 three-colour columns at both origins. The Gram determinants above give uniqueness within these windows.

For the first marker launch the pair (20q₂,20q₃) is (13,21) at A and (24,10) at B. For the second it is (9,5) and (8,6). At B an independent check uses the [end detector](exterior_balance.md) with question weights (1,2,0)/3 or (0,2,1)/3. The conversion 17−432 Pr(match flag) gives the corresponding individual score. Inferring the two A scores from the B readings additionally needs the starting price difference p₁₂(0)−p₃₄(0).

## 2b · A clock comparison that could fail

Suppose the exposure derivative on each active link is the average of the two holders' calibrated duration slopes there. Assume equal baseline intervals. Compare from the chosen start through the last B, including waits. Ask whether all six accumulated duration changes can coincide. This is an additional terminal comparison, independent of agreement on causal order.

Let h=0 for B,A,B or 1 with the earlier A. Denote the largest absolute difference of two active holders' slopes at their shared visit by D. **Equal accumulated changes imply D ≥ 1/(4+2h).** To prove it average any solution with its reflection, which cannot increase D. The two central holders then agree on each B. If the ends of every active link had identical slopes, holders 1 and 2 would accumulate 1 and 3/2 respectively. The two B visits can correct that difference by at most D/2 each. Each A can correct it by at most D. This gives the bound.

It is sharp. Set d=1/(8+4h). Take the following triples of slopes for holders 0,1,2 and reflect them for 3,4,5.

| Visit | 0 | 1 | 2 |
|---|---:|---:|---:|
| Earlier A if present | 0 | d | −d |
| B | −1/2−d | −1/2+d | 1 |
| A | 1+(1−h)d | 1/2+d | 1/2−d |
| B | 1−d | 1+d | 0 |

Each holder accumulates 3/2−(1+h)d. All durations remain positive for sufficiently small changes. No left-right preference is necessary. If terminal changes can differ, simply assigning both holders the link slope also works. An independent clock experiment would have to resolve duration ratios during the contacts and compare the accumulated intervals. The measured colour data alone establish neither that clock response nor a deformation of proper length.
