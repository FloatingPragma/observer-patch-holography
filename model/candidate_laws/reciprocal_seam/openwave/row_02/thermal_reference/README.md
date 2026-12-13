# Can the home frequencies weigh one charge?

**The preparation frequencies and the cold field fail a common equilibrium test.** On the same Level 202 contacts, moving a spectator reverses the price of moving the lower weak charge. Neither move changes the odds. With two copies, observers can even reach a cheaper outcome that the initial preparation omits.

[Predicted readings](readings.json) · [Calculation](measure.py) · [Independent checks](test_reference.py)

## Compare four preparations before any split

Use footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. The archive supplies the [three hexagons and spectator charges](../light_balance/support/receipts.json). All eight placements below are fresh calculations on this closed aperture. They use the stationary electric gradient for each charge assignment and the [c5 field ground](../../../SPEC.md#declared-construction) about it. The archive supplies no joint thermal sample.

Use independent home draws with [load weights 1, 5, 1](../../../coupled/coupled_run.cpp#L121-L125). In the [sharp electric comparison](../../../coupled/electric_run.cpp#L77-L84), leaving the held half of the normalized five-level pair unread gives each single label probability 1/5 conditional on one load. Thus every resolved 13-site word has probability 7⁻¹³. Counting colours together multiplies each by three per colour site. Ordinary service leaves all these words unchanged on every link. These odds concern this marginal and this preparation. A joint phase experiment retaining the reference has a different reader.

Keep colours at 644, 666, 691, 996, 998 and 1016. A (664) and H (688) have one lower and one upper between them. So do 999 and 968. The remaining three sites are vacant. All four choices have the same inventory. Sum squared stationary seam readings in thirds and divide by 36, omitting the common ground contribution.

| Other lower | Lower at A | Lower at H | H minus A |
|---|---:|---:|---:|
| 999 | 355/1008 | 271/1008 | −1/12 |
| 968 | 79/252 | 47/126 | +5/84 |

The [reversal experiment](../light_balance/support/fringe/README.md) resolves these two gaps separately. Here the odds ratio p(H,999)p(A,968) / [p(A,999)p(H,968)] is **1**. At inverse temperature β, weighting the stationary costs gives exp(β/7). Even arbitrary multiplicative weights per site and label cancel. Equality forces β = 0, which would give equal weights to the zero and one quantum outcomes. The cold field gives the latter zero weight. This tests the equilibrium premise of the [Gibbs energy identification](../../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean). It allows no extra interaction besides the measured field and additive site terms.

## Can a more expensive outcome be more probable?

Keep 644 vacant and fill the other twelve places with three lowers and nine singles of one colour. On two independent copies compare these lower positions.

| Copy | Higher placement | Work | Lower placement | Work |
|---|---|---:|---|---:|
| 1 | 665, 998, 999 | 1795/1008 | 665, 689, 999 | 75/112 |
| 2 | 666, 689, 691 | 1891/1008 | 666, 691, 998 | 101/144 |

Together they drop **16/7**. At each site even the counts of each label across the two copies agree. The three unit-area face columns C have Gram matrix 7I minus the all-ones matrix, hence stiffness 4, 7, 7. The twelve zero directions of CCᵀ are gradients fixed by the charges. They supply no additional oscillators. A quantum of stiffness k costs Ω = √(k − k²/36) in the conserved quadratic. Even after adding one slow quantum on copy 1, the final energy is lower by 16/7 − 4√2/3. Using the principal rotation frequency 3 arccos(7/9) instead keeps that sign. On the field costs alone, no one of the 220 placements spans a one-quantum drop in one copy. The entire range is 95/63.

Observers can test the connection between the outcomes. With propagation parked, exchange along 998–665–667–666–689 and retrace the first three links in reverse order. The intermediate stocks return. Each copy writes four thirds along the path, with opposite signs on the two copies. After removing the change in stationary gradient the squared circulating readings are 64/3 and 128/21 in the two stiffness spaces. The [displaced ground](../light_balance/support/fringe/WORK.md) gives mean occupations qₖ equal to those numbers divided by 36Ωₖ. Given both higher placements with the cold field, the chance to read both lower placements and exactly the one designated quantum is q₄ exp[−2(q₄+q₇)] = **0.145345184421**. The inverse transition has equal strength. Its incoming one-quantum event has zero probability in the same home ensemble. The exchange sequence and ideal number projection are supplied.

The populated higher outcome and missing cheaper outcome violate two-copy passivity if arbitrary cyclic interchanges of the two energy outcomes are available. Swapping just those populations would reduce the mean energy. The seven bookings also act on other inputs. They establish a transition matrix element, leaving selective work extraction and controller costs untested.

These comparisons reject this combined reference as a thermometer. Even in a separate equilibrium bath, replacing E by E + λN and the material chemical potential μ by μ + λ preserves every weight based on E − μN. Inferring one charge's cost from different load populations would require a calibrated exchange with a reservoir whose chemical potential is independently known.

## Reproduce

From RER with the adjacent Collider and [mounted archive](../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.thermal_reference
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_reference"
~~~

The tests use the deposited aperture without the archive.
