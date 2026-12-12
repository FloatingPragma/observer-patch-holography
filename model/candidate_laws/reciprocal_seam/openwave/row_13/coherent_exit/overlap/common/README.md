# Waiting for the same count on both arms

**Neutral, even after selecting a split.** When every alternative waits for the same number of intervening comparisons, the neutral exchange score cannot exceed **seven** in any disconnected placement. This includes arbitrary positive detector weights fixed beforehand. On the positive preparation the list of possible charge readings alone cannot settle that boundary. At 2,108 intervening comparisons one split admits at least 63 different assignments within the peak allowance. The quadratic estimate on their support exceeds seven. The [detector calculation](attainable/README.md) now gives an actual conditional score above 7.01159 with a supplied controller and 0.316405 or less per heralded trial.

[Design](DESIGN.md) · [Neutral check](calc.py) · [Positive example](witness.py) · [Recorded comparisons](receipt.json) · [Independent recurrence test](test_common.py)

Use the [same two preparations, peak field allowance, clocks and two-angle detector](../README.md). Keep every probability including the 1/108 selection of the initial probe class. Only the timing condition changes. After the first set of bookings the participating observers compare equal additional counts under c3 and c6. Choose one nonnegative count n across all competing histories before examining any charge. Then perform the second set. No global time is inferred. The intervening delay can vary across distinct experiments, each subject to the bound. Under adaptive timing the earlier **per-attempt** bounds still apply. Here we test the **conditional** score given a disconnected placement, exterior probe and fixed grouping.

## Two paths can require contradictory waits

For each possible sharp charge assignment, retain every first matching that passes the earlier lower-price test. To reach a specified final placement, every site with different initial and final occupancy must be touched in the second matching. Every chosen pair must exchange both occupancies and probe flags consistently with the destination. Cover the required sites first, then enumerate all optional disjoint pairs. The resulting charge assignments agree with the earlier unconstrained enumeration on every exceptional block.

With the same [certified line estimates](../pairs.py), a necessary condition for path x is

    x₀ + Σⱼ xⱼ cos(n θⱼ) ≤ 0.

The constant includes the work allowance and outward error bounds. Suppose two paths x and y occur in the same comparison. For all positive a and b,

    a x₀ + b y₀ ≤ Σⱼ |a xⱼ + b yⱼ|.

Check (a,b) equal to (1,1), (1,2), (2,1), (1,3) or (3,1). A violation rules out the pair at **every** common delay. Two assignments conflict only when **every** pair of paths to them has such a violation. Skipping easy paths or missing a violation only enlarges the support if the corresponding assignments are allowed together.

Apply the [score test](../README.md#why-interference-cannot-spend-a-rare-opening-twice) with a uniform ceiling of seven. All neutral placements and groupings pass directly except 21. Their 601 conflicting assignment pairs leave 129 maximal sets with no detected conflict. Every possible support is included in one of these sets. Twenty have at most 54 assignments and pass by the uniform eigenvector estimate. All 109 larger sets pass with the integer certificates of [the diagonal inequality](../Budget.lean). This closes the neutral bound for every common wait on this controller.

## A positive split that defeats this method

The positive core can finish at (6,7,10,11,20,36,37,39,79), probe 9. Station 79 is isolated from the other eight. Fix partition 20, indexed from zero in the [partition recursion](../../support.py). Each positive receipt entry gives the output assignment, the sharp input and the two lists of exchanges. All 63 examples meet the allowance at both appointments by **upper** prices with the full launch residual. Each is a separate feasible history. No coherent preparation of their proposed relative amplitudes is assumed.

To check the sufficient prices, round every base cost upwards. For each trial line evaluate the cosine by the recurrence T₀ = 1, T₁ = 1 − λ/18 and Tₖ₊₁ = 2 T₁ Tₖ − Tₖ₋₁ with the exact trial coefficient and output rounded down to a grid of 10⁻¹¹. An error at one step contributes at most the number of remaining steps plus one times its magnitude, since |sin(mθ)/sin θ| ≤ m. The total rounding error is bounded by n(n+1)/2 grid units. Trial eigenvalues are accurate to 10⁻⁸ and the derivative of arccos(1−λ/18) has magnitude below 1/5 on the certified intervals. Add 200n grid units for this angular uncertainty. Use the earlier projector allowances separately. A second implementation skips the spectral lines, iterating the impulse recurrence on unit seam columns with a grid of 10⁻¹⁴. Each rounding vector has norm below 11 grid units for 105 seams. The same forcing bound in the orthogonal eigenbasis covers the accumulated error.

On these 63 words let A be the restricted assignment adjacency and start with all ones. Apply I+A ten times. The resulting integer vector v satisfies

    vᵀAv / vᵀv = 504780003786617710508 / 71992205179433450193 > 7.01159.

This exhibits a limitation of the support argument. The measured score also depends on attainable probabilities, path records and the phases of the actual comparison. The earlier all-attempt result includes those possible losses and continues to exclude seven on average. The [independent calculation](attainable/crosscheck.py) checks the effect of recording the input or reversing the detector. None of these experiments establishes free baryon binding.

## Replay

Use the [parent environment](../README.md#replay). The verification command compares the entire saved record. `--create` writes a missing record only.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit.overlap.common
python3 -B -m "$m.replay"
python3 -B -m unittest "$m.test_common"
~~~

Reciprocal Seam, release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are finite calculations on commissioned comparisons. The recurrence check shares the verified source, chart, grounded inverse and assignment generator. It uses its own propagation and price calculation.
