# How many copies can separate within the mean allowance?

**A large fraction can separate.** Keep every trial after the launch herald. Identify the occupied nine, outside companion and fixed grouping before choosing the terminal exchange setting. Count every failed inventory as a lost core with zero score. Compare mean field work at release of the controls on the [same preparations](DESIGN.md) as the [motion receipts](result.json).

| Reading | Neutral | Positive |
|---|---:|---:|
| Attainable separation fraction at 1/150 | 41.3754% | 92.2968% |
| Upper bound including failures at 1/150 | 42.2842% | 93.2805% |
| Upper bound with no increase in mean work | 0.9955% | 1.5179% |
| Upper bound at the connected programme's work and score guarantees | 26.9432% | 89.1805% |

The first three rows require at least 7.999999 out of eight. For the last use the tighter reported deficits for the connected programmes. These bounds use only work and score. The actual connected examples have no splits.

To realize the first row randomly book the disconnected programme on that fraction and leave the others at their original connected placement. Keep the assignment, compare like terminal blocks and average scores with the actual weights. Both arms meet the signal requirement. The upper increase on the apart arm times its fraction stays within 1/150. This uses the commissioned controls and an ensemble budget. It gives no spontaneous split rate or per-trial power limit.

## Proof including all failures

Use the [uniform projection argument](../intact_release/README.md#how-much-could-an-imperfect-restriction-hide) at each valid placement. Write U,V for squared lengths along and perpendicular to the uniform word vector. With uniform mean price μ, variance v and positive penalty L, the [variance inequality](Work.lean) bounds each work contribution below by

    (μ − v/L) U − L V.

Let c and s be the smallest valid coefficients μ − v/L for connected and disconnected placements. For total lost fraction p including failure mass f, with V now summed over placements, work W satisfies

    W ≥ c(1−p) + s(p−f) − (s+L)V.

Indeed s exceeds c, and failed work is nonnegative above the common vacuum. The exchange graph's gap of three gives 8f + 3V ≤ D when the score is at least 8−D. Thus if W ≤ B,

    p ≤ [B − c + (s+L)D/3] / (s−c).

This includes altered correlations provided the same placements and groupings determine the blocks in both comparisons.

## Checking all placements

[Calculation](mixed.py) · [Exact moments and bounds](mixed.json) · [Independent near-minimum checks](test_floor.py)

On the same Level 1 enrolment include every neutral layout with μ ≤ .611 and every positive layout with μ ≤ .634. The neutral search bounds each site's six outside distances by the six smallest eligible ones. The positive search uses additive triple prices. The connected/disconnected counts are 244/21 and 603/1210 respectively, counting unordered triples and ignoring the neutral probe's position. Reprice all 81 words per layout. Verify each minimum with a second grounded inverse.

Outside these cutoffs each word price obeys w ≤ rμ with r = 8 neutral or 9 positive. Each seam's steady reading vector over 81 words lies in the span of the charge columns. This space has dimension at most r by total neutrality and the silent neutral probe. Permuting groups and seats acts transitively on words and preserves this space. The orthogonal projector therefore has constant diagonal at most r/81. Cauchy–Schwarz bounds each squared reading by r times its mean square. Sum over seams. Hence v ≤ (r−1)μ². Up to μ = 2 the resulting lower bound μ−(r−1)μ²/L increases, and beyond 2 use v ≤ 12μ from the resistance bound. Both exceed the retained minima at the tested penalties.

Check the same minimizers at both endpoints of the penalty range, which suffices by linearity in 1/L. Minimize the certified fraction over integer penalties up to 600, starting at 190 neutral and 100 positive. The budget winners are 219 and 106. No optimality over all inequalities is assumed.

Replay from the research repository root with

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.common_motion.mixed
