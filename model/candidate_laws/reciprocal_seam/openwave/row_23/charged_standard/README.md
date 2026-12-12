# When does the cheapest local charge become visible outside?

**[Can observers measure the price of one charged source?](../charge_origin/README.md)** At holder 10, three exchanges costing 1/18 each recover a field price of 1/6 if the cost is a sum over contacts. A similar calibration works at 44 of 53 centres without changing the inventory. A separate price for each colour can mimic the remaining strength change. The comparisons still leave the rest mass and the onset of a change in strength open.

**The least steady field work with any nonzero local charge is 1/6.** A lower surrounded by three compensating colours attains it. Another visitor exchanging places outside those four reports no change in its bill. The next distinct minimum is **0.202918707442**. One colour has moved one link. A visitor at 77–79 now records a change of magnitude **0.012672880**.

The two prices are thresholds for **balanced charge patterns**. All cut sums together still total zero. The calculation does not identify a lightest isolated charged particle or a mass. It gives an independent way to test stationary changes missed by the [ordered phase comparison](../scale_response/README.md). In a class of 79 spatial strengths, the external bills leave exactly one ambiguity after calibration. This ambiguity has the same effect as a cost per charge. The row's intrinsic running and onset remain open.

[Reports](result.json) · [Producer and rank checks](study.py) · [Independent tests](test_standard.py) · [OW23 target](../../solutions/row_23.md)

## Which standards can the observers compare?

Use the complete Level 1 component of observer 0 on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the contact chart and three strict openings. The preparations and bills are calculated follow-ups on this chart. Use [the declared charge calibration and c2–c6](../../../SPEC.md#declared-construction). Each holder totals signed outward readings in thirds. On separate copies compare field work above the common transverse vacuum, at fixed zero magnetic centre. No fresh service or exchange occurs during the wait. The stationary gradient is unchanged for any matched count of continuing local records.

Write D for outward incidence, L = DDᵀ and G for the inverse of L on balanced charges. The [conserved work decomposition](../../row_13/radiation_exchange/PROOF.md) gives least work W(q) = qᵀGq/18 on sharp charge readings q. A gradient DᵀGq attains it with no radiation. Extra radiation cannot lower this floor. The following extends the [local lower standard](../../row_14/probe_budget/README.md) to a census of the first two distinct minima.

1. A balanced nonzero pattern needs k ≥ 1 holders of −3. The outward sum across their cut is −3k. At most 3k links cross it. By Cauchy–Schwarz, W ≥ k/6. With one negative holder of degree at most two the bound rises to 1/4.
2. Equality at 1/6 therefore needs three links carrying one inward each and zero on every other seam. Conversely each of **53** degree-three centres h supports exactly this charge pattern sₕ = −L eₕ, with eₕ the unit vector at h. It has −3 at h and +1 on each neighbour. Its potential is −eₕ up to a constant. Stocks with identical charges are unresolved here.
3. For one negative at a degree-three centre write q = sₕ + δ, where δ moves colours among the other holders. Then δₕ = 0, giving the exact orthogonal sum W(q) = 1/6 + W(δ). Moving r colours off their original sites gives ‖δ‖² = 2r. Since each vertex has at most three links, summing (xᵢ−xⱼ)² ≤ 2(xᵢ²+xⱼ²) gives L ≤ 6I. Hence 18W(δ) ≥ r/3.
4. For one change x to y, 18W(δ) is the resistance (eₓ−eᵧ)ᵀG(eₓ−eᵧ). All 3,160 pairs give a unique cheapest pair 37–78, R = 0.652536734, strictly below 2/3. This beats every two-colour change. There are four allowed centres, 9 and 39 for 37 → 78, 20 and 79 for the reverse. Each gives (3+R)/18. These are distinct stationary preparations. A booked swap alone could also launch radiation.

The minima concern configurations with definite nonzero local charge, or support restricted to that sector. Arbitrarily diluting a signal with uncharged outcomes defeats any positive lower bound on the unconditional mean.

## A second charge tests the prediction

Use a lower at the centre, one colour at each tip and neutral upper singles elsewhere. In every probe run add a colour at a, another two at 19 and 45 and a balancing lower at 12. Prepare the stationary gradient of the whole inventory. Compare two source placements i and j on matched copies. For both placements require a and b outside the source and away from the three fixed returns. Read the price of one terminal full swap from a to b. All stocks remain singles. There is no intermediate mixing, energy selection or inverse operation.

For oriented link (a,b), define d = eₐ−eᵦ. The exchange changes its electric reading by −1. The expected field bill is (1−2Eₐᵦ)/18 including the circulating part of the kick. Initially the mean magnetic field vanishes and fluctuations cancel in the difference. The first bill minus the second is therefore −dᵀG(qᵢ−qⱼ)/9. The visitor and its returns cancel. A star produces zero on every exterior link. Moving one tip adds a dipole whose response is fixed by the chart.

| Source comparison | Visitor | First bill | Second bill | Difference |
|---|---|---:|---:|---:|
| 1 versus 10 | 0 → 4 | .175896273 | .175896273 | 0 |
| 9 versus displaced 9 | 77 → 79 | .005425720 | .018098600 | −.012672880 |
| Same, held | 38 → 39 | −.015220581 | −.026989581 | +.011769000 |

A negative bill means returned field work. All 86 allowed links for 1 versus 10 and 90 for 1 versus 66 give zero difference. The last comparison uses all 91 allowed links. The changes follow from the measured charge profile. In particular, the threshold that makes the source externally visible need not change the interaction.

## Exactly what could be hidden?

As an alternative allow an arbitrary scalar gain g on each positive eigenvalue λ of the owner Laplacian, replacing the stationary price by qᵀG g(L)q/18. Keep the remaining transverse cost fixed. Assume a total-work meter includes any such extra price. A meter hardwired to read just the native electric square could miss it. These scales are measured from enrolled contacts. They have no established conversion to physical momentum.

For a matched price difference the row on g at a normalized spatial profile v is

    −(dᵀv)(vᵀ(qᵢ−qⱼ)) / (9λ).

For two stars the response reduces to dᵀg(L)(eᵢ−eⱼ)/9. Both g = constant and g = λ give zero because the visitor avoids the centres and their neighbours. Those are the only two invisible directions in this class.

* The integer columns Lᵏ e₁ for k = 0,…,79 have rank 80 modulo 1,000,003. Thus the real symmetric L has 80 distinct eigenvalues, including the uniform zero. Polynomials through degree 78 span arbitrary gains on the 79 positive scales.
* Choose 77 comparisons by pivoted QR on the geometry, with indices frozen in the script. Testing the integer columns dᵀLᵏ(eᵢ−eⱼ), k = 2,…,78, gives rank 77 modulo the same prime. This proves the claim without numerical rank decisions. The nonzero moved-tip comparison at 77–79 determines the constant part.
* Adding bλ contributes **b Σ qᵢ²/18** to the work. Every full swap and every branch of the strict and quiet rules preserves the charge multiset. The same holds for the inverse on its strict column. Any history within this inventory gets the same extra price offset. A common phase proportional to this offset at equal duration also cancels. This ambiguity survives every rearrangement on these operations. For example g = 1+λ/4 rises from 1.0196 to 2.3880, yet reproduces all 267 bill differences.
* An independent absolute reading of the star at 1 above the charge-free vacuum adds 2b/3 to its price and completes rank 79. This requires a common origin across inventories. A compensating per-stock rest assignment can hide the shift if that origin is unavailable.

Thus 78 independent matched differences suffice up to the inventory ambiguity, and fewer scalar differences cannot specify this entire linear class. No assertion is made for anisotropic kernels or arbitrary mixing of spatial modes.

## Calibration, control and replay

With the common work reference the inferred gains agree with one within 10⁻⁷. Use the independently priced R as a deliberate challenge by inserting g(λ) = 1+λ/(λ+R). This adds qᵀ(L+RI)⁻¹q/18 to the stationary work. It places a half change at the chosen R by construction. No theorem converts the displaced-colour cost into a spatial threshold. The producer solves this control in integer arithmetic without computing a spectrum. The same external swap at 0–4 now sees −.004025992. Inversion recovers gains **1.107267 to 1.894828**. The three models predict their 189 remaining comparisons to within 10⁻⁹ work unit. These are internal checks on a common chart. The choices of centres and examples followed exploratory inspection.

For absolute error 10⁻⁹ per simulated bill and per absolute reference, multiply each inverse row's absolute sum by twice that error, counting the reference column once. The largest estimated gain error is bounded numerically by 0.0000247 with exact calibration. The rank and direct work claims use integers and rationals. The conditioning estimate uses floating point. These are expectations with a sensitivity calculation, without a sampling claim.

Run from the research repository root

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.charged_standard
.venv/bin/python -B -m "$m.study" --mounted
.venv/bin/python -B -m pytest -W error -p no:cacheprovider -q --pyargs "$m.test_standard"
```

Omit `--mounted` for the bundled archive. Tests reconstruct flows from an independent incidence solve, check actual signed swaps, enumerate single-tip alternatives and refit all spatial gains by singular vectors. In the receipt, −1 identifies displaced 9. Each report lists both centres and visitor endpoints, then native and inserted bills for each centre in 10⁻¹² work units. Contact-control bills equal native bills. Absolute source prices are rational strings in native, inserted, contact order. Zero-based selected indices specify the calibration set.
