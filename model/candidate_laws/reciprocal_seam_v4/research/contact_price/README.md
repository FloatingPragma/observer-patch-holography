# Measuring the cost of a transfer from two local records

**One isolated contact suffices for a price difference.** The two observers compare how often the stock moves and how often the exchange sign is odd. In the registered model these readings recover the change in electric price in units of the exchange rate. They also predict a constraint across the weak pair, the two nine-stock preparations and the unit probe. A price that is the same on both sides of the transfer remains invisible.

[Separation and the six-stock cut](SPLIT.md) · [Plan](PLAN.md) · [Terminal probabilities](read.json) · [Experiment](read.py) · [Independent word counts](test_read.py) · [Lean identities](Prices.lean) · [Registered contact](../../SPEC.md#the-local-comparison)

## What holders 16 and 12 compare

Prepare 16 vacant, 12 occupied and the outward link at 16 equal to f. Supply the corresponding held exterior. After one matched exposure on this single active contact read the transfer frequency p. On separate copies read the odd probability o for the whole exchange, including its link update. Count every attempt. This needs the calibrated sign reader already used for [switch work](../../SPEC.md#switching-contacts). No location record may be left before the sign test.

Let u and u+Δ be the two diagonal costs in phase units. With exchange g(I−S) the starting mean is u+g. The final mean is u+pΔ+2go. The active generator is constant during this comparison. Hence

    Δ/g = (1−2o)/p                        for p > 0.

This is a direct inverse on the stated two-word block. The transfer probability alone is even in Δ. Reversing the preparation interchanges o and 1−o. Copying the location before the sign reading gives o = 1/2 even when Δ is nonzero. If each measured probability differs by at most ε and the reported p exceeds ε, the error on the reported ratio r is at most ε(2+|r|)/(p−ε), by subtracting the two linear identities. Absolute costs below use the declared g = π/4. No conversion to seconds or physical energy has been calibrated.

The wiring comes from Level 1, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The ordered inputs on the [Level 202 rim](../occupied_exchange/README.md#the-three-tags-after-release) use manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are predictions on fresh inputs. The cross-level implication uses the same local law and phase convention at both levels.

## What one contact predicts for a pair and for a group

Write F = (Q,Q′) for the two signed cuts in thirds, with Q′ = Y−Q. A colour crossing the cut adds (1,1), an upper adds (0,−3) and a lower adds (−3,0). The registered price is V(F) = Q²/108. In the alternative controls Q′ is reconstructed from the specified ordered charges and exterior. We test those controls as separate laws.

**A two-probe prediction.** At zero field compare the lower transfer with the upper transfer. Subtract the two recovered price changes to obtain d = V(3,0)−V(0,3). The two alternatives of the [strict opening](../occupied_exchange/README.md#three-choices-on-one-contact) on that contact differ by d. With the original exchange, a prepared odd pair gives an even reply after one isolated exposure with probability

    [d sin(w)/(2w)]²,       w² = g² + d²/4.

In the odd/even basis the common part drops out, the diagonal splitting is 2g and the off-diagonal is d/2. The two probes give d = 1/12 and predict .001406389 on the registered price. Directly exponentiating the pair block agrees. On the reflected mean d = 0 and the odd signal is exact. The longer three-holder release has additional motions.

Take the original coherent N or P preparation with a left vacancy, nine occupied ranks, zero incoming flux and the balancing companion immediately outside. For **every homogeneous quadratic** V = aQ²+bQQ′+cQ′², the initial mean link difference P minus N including the return link is exactly **22d/9**. The exchange mean cancels by weak reflection for the same active contacts. Under the unaltered price the difference is +22/108. Of this, +9/108 is on the return link and +13/108 on the other links. Under a reflected quadratic it is zero. Perfect protection of the isolated weak sign for every exposure forces the quadratic difference to vanish. A higher-order control V = (Q²+Q⁴/36)/108 breaks the two-probe prediction for the group, while the isolated pair formula still holds.

**A stronger test for any cut price.** Assume only that reversing both signs reads the same price. Let D(x,y) = V(x,y)−V(y,x). Expand the two signed preparations on all 3,888 words each. The electric term is diagonal. The [full count](test_read.py) and the separate calculation on 81 compressed words give

    162 × (P−N) = 90 D(2,−1) + 198 D(3,0) + 18 D(4,−2)
                   + 36 D(4,1) + 18 D(5,−1) + 9 D(6,0).

Each coefficient is the difference of the total squared amplitudes visiting the indicated cut, before dividing by the normalization 162. For a quadratic, D(x,y) = (a−c)(x²−y²) and d = 9(a−c), proving the formula. More generally all coefficients are positive and |x| > |y| in every term. Thus **no nondecreasing price of |Q| alone can make the neutral preparation dearer here**. Any proposed price that does reverse this complete comparison must give a negative D on at least one of the six listed pairs. This is a diagnostic with a testable alternative. It does not exclude a neutral mass excess measured by another preparation, a rest measurement or a different interaction.

## How many comparisons for the whole price table?

On both classes allow every permutation of the nine labels and one vacancy. There are 24 cut readings up to reversal, including the [17 initially present](../occupied_exchange/README.md#why-at-most-three-cut-prices-remain). Two readings are neighbours when moving a stock across the vacancy connects them. The graph has 55 distinct edges. Choose a breadth-first tree from (0,0) using only the sorted cut labels. Set the common zero there. Add the signed differences from 23 contacts along the tree, at most four steps per entry. The remaining 32 transfer and sign predictions follow by subtraction and the [two-word formula](../../SPEC.md#the-local-comparison). Maximum absolute error is below 10⁻¹² for each of the three price laws. The 23 electric calibrations have p > .497.

This number is minimal for an **arbitrary even table** under isolated single-difference probes. Fewer edges leave disconnected components whose relative offsets can be changed without affecting any probe. The independently assembled incidence matrix has rank 23. If one assumes an even electric-only function, the readings 0 through 6 require just six successive unit differences. The controls compare predicted Born probabilities within each model. None is a blind measurement of nature.

## What remains hidden

* **Group identity and mass.** For the [three signed groups](../occupied_exchange/README.md) the initial whole-line result agrees with the separate large calculation. Adding .25 to the price of each upper during the contact changes neither p nor o, since the same stock occurs on both sides. The neutral nine contain one more lower and one fewer upper. Their assigned share relative to P can shift by .25, enough to reverse an ordering. The mobile or held companion carries the opposite shift. The price of a particular prepared line cannot settle the rest masses of the nine. The [independent reference problem](../price/README.md) remains. An independently calibrated energy exchange that changes the local composition would test the hidden term.
* **Scale.** With the same unit colour probe on backgrounds f = −3 through 3, recover Δ(f) at (f,f). The normalized difference 54[Δ(f)−Δ(f−1)] is one at every tested step under both electric and reflected prices. For the electric square the equality holds for every f with resolvable transfer. The fourth-power control ranges from 1.02778 to 2.52778. Thus the reader can detect a nonlinear local price. Changing an imposed flux supplies no probe of radius by itself. The [spatial comparison](../circuit_pilot/SCALE.md) still needs an onset that follows a separately measured core across apparatus sizes.
* **Switching.** Identification of each fixed contact cost cannot bound [work supplied by changing the contacts](../switch_work/README.md). The sign on a fresh comparison is essential. A measurement that first records which alternative happened erases exactly the interference that measures the price.

[Lean](Prices.lean) verifies the scalar recovery, sign of the weighted sum, quadratic reduction and unit curvature. The operator hypotheses, enumerations and scope are checked separately. From the research root omit `--mounted` for the deposited checks only.

    python -B -m model.candidate_laws.reciprocal_seam_v4.research.contact_price.read --mounted
    python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/contact_price
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/research/contact_price/Prices.lean)
