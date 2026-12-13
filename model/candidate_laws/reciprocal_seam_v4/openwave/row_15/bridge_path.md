# Can one continuous sweep action also add on disconnected copies?

**No on the six-holder experiment with these two continuations.** Start with the action obtained by scaling the joined source from zero. Keep the clock fixed and remove only the middle exchange continuously in the calculation. On the resulting isolated triples this prescription assigns two preparations prices differing by **π radians per sweep** even though every separate local mean agrees. No additive sum of two local prices and a constant can do that.

[Joint comparison and controls](test_bridge_means.py) · [Continuation certificate](test_bridge_path.py) · [Endpoint certificate](test_bridge_endpoint.py) · [Joined action](joined_action.md) · [Shorter delays](history_bridge.md)

## One observation that can distinguish the inputs

On the [same holders](local_join.md#what-the-holders-compare) from 1557806156 to 1557804864 use the two isolated triples with the electric wait in count three. This is a simulated follow-up on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the same exterior, writes and parked faces. Let L and H be the **lowest and highest odd** stationary lines of one isolated triple under interchange of vacancy and upper. Their short prices are l = 1.084223 and h = 3.434943. The lowest even line used in the [resonance test](resonant_bridge.md) is different.

Prepare either of the normalized coherent pairs

    Φ = (L⊗L + H⊗H)/√2,       Z = (L⊗H + H⊗L)/√2.

Both have the same one-side statistics throughout the isolated motion. Each marginal starts as the equal mixture of L and H and undergoes the same local visits. Even separate observations on the two sides can distinguish the **correlations** once the observers compare their records. For example, reading the local line on both sides gives equal labels on Φ and opposite labels on Z.

On fresh copies compare the complete three-count return to a matched bypass at reference angle l+h. The joint plus rates are (1 + cos(h−l))/2 = .148387 on Φ and 1 on Z. An absolute error .001 easily resolves the difference. Supply coherent preparations and the common phase reference. The test distinguishes the alternatives at registered counts. It cannot by itself distinguish any two assignments of whole turns.

## Two ways of reaching exactly the same isolated sweep

In the [visit action](joined_action.md#deriving-the-finite-action), d multiplies all three visit generators. Within the final visit let r multiply **only** (π/4)(I − S) on the bridge, leaving the electric term intact. Write U(d,r) for the ordered sweep. These are mathematical interpolations for the action. The experimental controls are at d = 1 with r = 0 or 1.

* At r = 0 scale d from zero to one. On the independent inputs the local actions add by the [independent-copy argument](../rest_reference/additive_clock.md#why-a-joint-crossing-cannot-change-the-sum). Each half stays within a turn.
* At r = 1 scale d from zero to one. Then keep d = 1 and take r back to zero. Require a continuous Hermitian price whose exponential with factor −i is the sweep, starting at zero.

The second path gives the following endpoint prices.

| Isolated input | Sum of short local prices | Carried back from the joined action |
|---|---:|---:|
| L⊗L | 2l = 2.168446 | 2l |
| H⊗H | 2h = 6.869886 | 2h − 2π = .586701 |
| Z | l + h = 4.519166 | l + h |

The mean on Φ is therefore l+h−π, exactly π below Z. A sum of arbitrary Hermitian local prices, even different on the two sides, gives both the same mean. Equivalently the first two rows summed minus twice the third must vanish for any such sum. Here it is −2π. One of the three means must miss by at least π/2, even allowing a constant offset. If the local prices generate their own sweeps with no extra offset, their adjustments are integral turns. The errors in units of π are then integers, so at least one miss reaches π. For identical lifts on the two sides the H⊗H error is an odd multiple of 2π. These three bounds are sharp on the table. Start from the short prices, remove one turn from H on one side for the unequal convention, and then add π/2 to every pair mean for the offset convention.

This rules out satisfying both paths and additivity at once. It requires neither an assumed common price for separated stocks nor a detector that measures fractional counts. It does require continuity of the assigned sweep generator on the two paths. The ordered visits remain well defined. A different energy comparison or a different path must be justified independently.

## Why the representatives on the second path are forced

Use the [neutral exchange sum N and reversal R](joined_action.md#deriving-the-finite-action). All three preparations belong to N = 0 and R = +1. Reversal exchanges the half factors. For any fixed lower positions the two neutral pairs are each antisymmetric. The two within-half interchanges contribute −2 times their product. Among cross interchanges the two equal-label swaps contribute +2. The remaining terms cancel on the orders with both uppers on one side. This gives N = 0 exactly.

In this 18-dimensional sector the integer matrices in the test give the orthogonal projector (I+R)(N−2I)(N−6I)/24. Each visit preserves it. The trace of the sector price along either leg must be

    d [3 × 414/108 + (π/4)(34 + 34 + 16r)].

This follows by taking determinants, continuity and the zero starting price. The [integer check](test_bridge_path.py) follows an empty arc on each leg as in the [fragment calculation](fragment_flow.md#following-an-empty-arc-instead-of-labelling-every-crossing). At each centre it places the representatives inside a single turn with the specified trace. If the arc left over has length g, the chord to its midpoint is at least g/π. For interval length w the sector sweep moves by at most 5w on the first leg and πw/4 on the second. Indeed each exchange costs at most π/2 and the electric price is at most 1/2 per visit. On 76 and 23 intervals respectively, the verifier checks g above 16w or 3w respectively, plus .0001. The midpoint cut stays free on each interval. The trace agrees within much less than one turn, hence exactly by the determinant. Equal traces on overlapping cuts inside one turn force identical representatives.

The full 90-line spectrum is simple at the joined endpoint by the [endpoint check](test_bridge_endpoint.py). The discriminant is analytic on each leg and nonzero at their shared point. All degeneracies are isolated. A continuous logarithm commutes with the sector projector at every simple point, hence throughout. Inside the sector a competing continuous logarithm agrees with the constructed one near any point of equality because the sector prices fit strictly inside one turn. Thus it agrees along both legs.

At isolation the trace requires raising just one bare phase. The smallest is .413299, lifted to 6.696484. The next is .586701 and stays there. The resulting interval is [.586701, 6.696484] to displayed precision. The three rows in the table follow by reducing their known local sums into this interval. The endpoint angles are separated by more than .01 in this sector.

## Numerical enclosure

Use the [integer exponential check](fragment_flow.md#how-the-integer-check-bounds-rounding) with Q = 2⁴⁶. For dimension 90 limit the two-limb product inputs to 32Q, giving 90 × (32 × 2²³)² < 2⁶³. The endpoint residual allowance below 2 × 10⁻⁷ per normalized vector leaves all 90 true chords above .00038 and the six local ones above .043. The isolated signs are checked against the commuting complement.

For the smaller sector the verifier proposes a real 90 by 18 matrix B on this grid. For the exact projection P it checks the entries of 24(PB−B) below 100/Q and of BᵀB−I below 20/Q. Thus projection changes B by at most 168/Q in norm. Replacing PB by its orthonormal polar factor changes it by at most another 361/Q since projecting loses only the squared residual in the Gram matrix.

For each integer operator A and its proposed compression M the entries of AB−BM are below 150/Q. The norm error is at most 6040/Q. The squared-cut matrix has norm at most 54 and each exchange sum at most four, so the respective M norms are below 55 and five. Replacing B by the orthonormal factor therefore bounds the compression errors by 67000/Q and 11000/Q. After division by 108 or multiplication by π/4 and dyadic scaling the visit error is below 20000/Q including rounding. Its exponential changes by at most that much. Each grid exponential of the compressed matrix has additional error below 10⁻⁸ by the degree-32 calculation. The Gram and phase residuals leave total unitary error below 10⁻⁷ and trace error below .00001, within the cut margins above.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bridge_endpoint" "$p.test_bridge_path" "$p.test_bridge_means"
~~~
