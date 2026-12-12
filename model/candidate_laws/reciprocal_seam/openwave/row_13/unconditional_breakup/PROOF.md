# A finite decision for each recorded charge history

[Question and readings](README.md) · [All prices](receipt.json) · [Branch reader](branches.py) · [Arbitrary-wait test](cycle.py)

## Static endpoint comparison

Let D be the owner-by-seam incidence, C the seam-by-face incidence and A the diagonal face areas. The charge measured at each owner is q = DE. Use the above-vacuum field work of the [prepared displaced copies](../uniform_release/README.md),

    18W = EᵀE + BᵀAB − EᵀCB/3
        = ‖E − CB/6‖² + Bᵀ(A − CᵀC/36)B.

The [area identity](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) gives CᵀC ≤ 9A. Since DC = 0, the gradient g = DᵀGq, with G a grounded inverse of DDᵀ, separates as a positive term ‖g‖². The remainder is the same form on the transverse displacement E − g and B. The free update preserves both parts. A sharp material word and its freely advancing displaced vacuum therefore have a well-defined work expectation above the common vacuum. This argument does not condition on outcomes of a microscopic transverse field measurement.

Always six sites have charge +1, two sites −3 and the other sites zero. At either negative owner the outward sum −3 requires squared sum at least 3 on at most three incident edges of g. If these two edge sets overlap, the common edge cancels on their union boundary. A sum −6 on at most four remaining links requires squared sum at least 9. Thus W ≥ 6/18 on every branch, even if a measurement erases every group tag. This is the [earlier two-star argument](../released_field/ElectricStars.lean) applied to the ten-stock inventory.

For both disconnected witnesses put the negatives at 0 and 9 and the six colours at 3, 4, 6, 11, 16, 37. Give the negative centres potential −1, elsewhere zero. In the neutral case retain an upper at probe 7 and place the remaining upper at 1. In the positive case 9 itself is the probe and the two uppers are at 1 and 2. All nine-site charges and totals agree after transported labels are assigned. Only six seams carry unit magnitude. Zero magnetic readings attain the bound exactly. The [receipt](receipt.json) also gives connected controls at 1/3. The [tests](test_breakup.py) check the own-site and group sums directly. This prices an endpoint independently of the prior launch history.

## Zero-work paths and first moves

A whole exchange on an oriented edge e = (a,b) changes E by d on that edge, where d = qᵦ − qₐ. The signed work increment satisfies

    18 ΔW = d² + 2d (E − CB/6)ₑ.

The prepared word has residual norm ≤ r about its gradient with r < 0.00175, so the approximation using gₑ has error ≤ r|d|/9 in work. This follows from the completed square and holds at every initial wait. Equal-charge moves leave all fields unchanged. Distinct simultaneous edges have additive increments. The test uses actual recorded charges to select later bookings. Its reproducible prices are expectations conditional on those records.

For each word, breadth-first search under equal-charge swaps stores the occupied set of the original nine and the probe position. Those suffice because the charge at every address is unchanged. The exact carried labels are restored by replaying a path from the initial list. When this search exhausts without disconnection, first unequal-charge prices depend only on the fixed charge field and the edge, including after every allowed prefix. With a fixed probe the two adjacent endpoints of a tested exchange must both be off the probe. With a mobile probe any enrolled edge is allowed. In the neutral trapped cases other than 47 every first unequal-charge move costs over 0.00633 with the probe fixed, over 0.01528 with it mobile. Any nonempty disjoint set of these moves also exceeds the budget.

For the remaining witnesses using several exchanges without waiting, sum the net integer shift k at each prefix. The upper price relative to launch is

    (kᵀk + 2gᵀk + 2r ∑ |kₑ|)/18.

A prefix that passes this bound is feasible. Failure of this sufficient test was never counted as rejection. In the delayed case the [recurrence](waiting.py) starts at zero and advances each signed impulse under the registered field step. The unknown launch residual advances independently. Add r|d|/9 to each predicted increment. This certifies the four-appointment witness. Every successful path fits even at zero additional work.

## Why neutral record 47 can only reverse

The core readings at 6,20,9,10,11,36,37,39,78 are (1,−3,1,1,1,−3,0,1,1). Probe 7 reads zero. Let a denote this charge pattern and b the one after exchanging 9 and 37. On either pattern all nine are connected. The uncharged member of the nine is surrounded by nonzero charges, so no equal-charge exchange can replace it by a vacancy, even if the probe moves.

At every visit to a the raw residual norm is bounded by R = 1/200. Indeed its squared value is at most r² + 18 × 10⁻⁶ by the ceiling and the same gradient at every return. A return may have less radiation than the initial launch. Count the **entire** budget above that gradient floor, at most R²/18 = 1/720000, as available again on each visit. With R replacing r above, every possible first move is too expensive except 9–37. Even combining the cheapest other move with the saving on 9–37 exceeds that full budget.

Let e be the unit edge vector on 9–37. The forward exchange writes −e. Write H = CA⁻¹Cᵀ. After n steps the conjugate electric reading E − CB/6 induced by a unit impulse is

    P₀ e + ∑ₖ cos(nθₖ) Pₖ e,       cos θₖ = 1 − λₖ/18,

where P₀ projects onto the kernel of H and Pₖ onto each nonzero eigenvalue λₖ. Eliminate B from the step to obtain the recurrence with coefficient 2I − H/9, initial values e and (I − H/18)e. This proves the formula by induction. There are 26 nonzero modes on the connected 80-owner, 105-seam chart. Since DC = 0 and rank C = 26, the kernel is precisely the gradient subspace. Thus the constant part of the signed change is already included in the gradient of b. At edge j the remaining departure from that gradient is at most

    R + ∑ₖ |(Pₖ)ⱼₑ|.

The [projector calculation](cycle.py) uses the floating eigensolver only to propose vectors. It checks all 26 rounded vectors and eigenvalues with integer arithmetic on the rational H. Normalized residuals are below 10⁻⁷. The 26 trial values exceed one and differ by more than 1/25. There is a true eigenvalue within 10⁻⁷ of each, and the rank leaves no further nonzero line. The distance from each trial value to every other eigenvalue exceeds 1/26. By orthogonal expansion the component of the trial unit vector outside its true line has norm below 26 × 10⁻⁷. The operator distance of the two rank-one projectors is the sine of their angle, precisely this norm. We add 10⁻⁵ to every absolute trial entry before summation and round upwards once more.

Insert these bounds in the price of every unequal-charge move from b except the inverse. Even counting the initial saving, the least resulting excess over the last visit to a is greater than 0.00109151, at 10–13. Each increment alone exceeds R²/18. A simultaneous inverse cannot fund such an increment either. By itself the inverse would restore the original gradient and hence cost at least the original gradient floor in final work. The disjoint increments add, so any extra unequal move breaks the ceiling. A return to a restores the bound R regardless of the waits or previous cycles. This closes the induction on all permitted schedules. It is independent of the preliminary search horizon.

## Local triple comparison

For a group reading z ∈ {−1,2} in raw thirds, the two colours read +1 and the weak stock reads z−2. Equal conditional probabilities under each of the three local transpositions imply uniformity on the 27 weak positions. The expected charge per owner is z/3. The mean product at two different owners inside one group is (2z−3)/3. Across groups it is the product of the two means. A recorded minority selection can destroy all global exchange contrast. For balancing probe charge −3s, each cross product with a member of group z is −sz.

With Rᵢⱼ the resistance computed from G, the price is −∑ᵢ<ⱼ Rᵢⱼ E(qᵢqⱼ)/18. At any fixed layout arbitrary mixtures over the minority label cannot beat the cheapest pure selection. Enumerate all connected triples off the probe by two seams sharing a centre. There are 174 possible triples per class. Distinguish the minority, choose two disjoint unordered others and count contacts between triples. Zero contacts gives three components, one contact gives two, and at least two distinct contacting pairs gives a connected nine.

The [search](trimers.py) rounds resistances down at 10⁻⁹. In units of 162 times the work the 45 coefficients have absolute value at most 18. Thus error is at most 810 scaled units in either direction. Keep every value within 1620 units of the best encountered and re-evaluate finalists over the exact 27 assignments. Counts and prices are checked separately using the energy of the mean field plus three group variances. These are minima for the specified charge statistics. They confer no automatic exchange visibility on the minimizing endpoint fields.
