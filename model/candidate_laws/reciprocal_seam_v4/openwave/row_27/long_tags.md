# Do two tags still arrive a million counts apart?

**Yes on the continuing three-holder comparison.** When 0 sends at counts 0 and 1,048,576, observer 12 first detects the two tags at counts 3 and 1,048,579. Their separation is unchanged. The second match rate oscillates. The test supplies the record horizon and does not establish a natural lifetime for the path.

[The two-preparation comparison](paired_lapse.md) advances both trials to a separation of 2²⁹ counts and cancels a fixed difference of tick units.

[Probabilities](long_tags.json) · [Integer calculation](long_tags.py) · [Native cross-check](test_long_tags.py) · [Clock assumptions](tag_intervals.md#what-bounds-a-clock-ratio)

## Record both results

Use the [one-percent mixture](../row_26/flat_strength.md#prepare-a-small-change-without-fitting-a-pull) on the Level 1 path 0–16–12. The receipt pins the preparation, prior protocol, release and manifest. These are simulated follow-ups. Count continuing records from release at each holder, with the supplied common appointment order A (16–12), B (0–16).

Use the [two-tag experiment](tag_intervals.md#two-records-per-trial). Replace 0's colour with an independent random tag or uniform blank at each send. At 3, 12 measures the first match, preserving coherence in the miss subspace. Retain **both** outcomes with their original weights and continue the same visits without resetting the path. Use fresh copies to check earlier stops. A single hit cannot identify the tag. Blank match rates are 1/3. With both tags the first match rate is .472845. All four probability columns below are per launch.

| Second send | First second-tag detection | Both hits | First miss then hit | Second hit total | Omit first test |
|---:|---:|---:|---:|---:|---:|
| 128 | 131 | .230001 | .255882 | .485884 | .490942 |
| 16,384 | 16,387 | .222986 | .271305 | .494290 | .501034 |
| 1,048,576 | 1,048,579 | .225142 | .270294 | .495436 | .489961 |

Each second tag differs from blank by more than .05 per attempt on each branch. Omitting the first measurement changes the second match by more than .004. Both differences resolve at .0001 error per frequency. Earlier tag-minus-blank differences vanish by the contact order.

## Why the timing persists

For **any** even second send D≥4, let f be a first outcome probability and u the joint weight of that outcome and odd A just before replacing 0. The first A preserves u. By the [two-contact identity](prompt.md), the second match rates on this branch are f/3 for blank and (5f+3u)/12 for tag. Adding the branches gives a contrast of at least 1/12. No stabilization of the material distribution is needed.

The calculation keeps the decimal repeat probability of 16 as a rational input, giving p = 3−4r. Its adjacent pair is (1−p) times the uniform even distribution plus p times the uniform odd one. Colour symmetry permits fixing the first ray. Propagate each projected outcome using (I+iS)/√2 for swap S, dropping only a common phase. For n=(D−4)/2 the odd weights satisfy

    4uₙ₊₃ − 5uₙ₊₂ + 5uₙ₊₁ − 4uₙ = 0.

The test checks the integer identity on the full 27-word operator before taking expectations. Thus uₙ equals a constant plus a sinusoid with cos θ=1/8. Values at counts 4,6,8 suffice. Binary powers of the matrix with rows (1,−63) and (1,1) give 8ⁿ cos(nθ) and 8ⁿ sin(nθ)/√63 in the first column. Arithmetic is integer until converting rates for display. The full native gates with all twelve settings agree within 2×10⁻⁹. An error δ in the preparation probability p costs at most δ in any joint rate by linearity.

For both tags the second match lies between .4783 and .5004 at every such D. Its nonzero sinusoidal amplitude excludes convergence. Indeed consecutive deviations a,b from the constant term have invariant a²+b²−ab/4. Convergence would require both deviations to tend to zero.

## What the clocks would say

Assume equal calibrated proper tick units, exact send intervals, a static comparison with unchanged total delay on the two like-phase sends and first arrival in receiver bin (k−1,k]. Then 1−1/D < N(12)/N(0) < 1+1/D. For the longest comparison this permits a difference from one of less than **0.954 parts per million**. The two unknown positions within the bins account for that interval. A drifting relay or detector can invalidate it. Comparing the [other send phase](tag_intervals.md#what-bounds-a-clock-ratio) already rules out a single delay for all appointments. No physical lapse, light path or common time origin has been measured here.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.long_tags"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_long_tags"
~~~
