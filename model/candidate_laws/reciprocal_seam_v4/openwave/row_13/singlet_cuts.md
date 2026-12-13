# Could two colour singlets lie on opposite sides of the vacancy?

**A gap between two such groups has probability below .033 on the mobile neutral nine and .028 on the positive nine at every chosen count.** This includes a colourless member breaking away on its own. The same contacts stay active in the price comparison. On the calibrated sector the smallest possible conserved mean of an input split across the vacancy exceeds **3.824 for N and 3.215 for P**. Both low lines of each preparation lie below the corresponding bound.

[Terminal and repeated records](singlet_cuts.json) · [Calculation](singlet_cuts.py) · [Checks](test_singlet_cuts.py) · [Mobile charge comparison](../row_14/mobile_charge.md)

## An extra question for the holders

Use the two supplied lines each for [N](mobile_nine.md) and [P](../row_14/mobile_charge.md), including any superposition or mixture. The ten active holders run from 1557806147 to 1557806862 with companion 1557806145 parked on the left. The path comes from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The trials are simulated follow-ups, with all writes, parked faces, fixed exterior and the same four matched continuing counts per sweep. Only the nine occupied members on the active path enter the split question. Including the parked companion would supply a separate colourless group by design.

At a chosen stop ask whether the nine could be divided along the path into two nonempty groups, each a colour singlet. The six positives carry the common three-colour chart. U, L and vacancy carry no colour. Here a singlet is invariant under common SU(3) rotations of its colour labels.

* A group of k positives picks up the phase exp(2πik/3) under the centre of SU(3). A singlet therefore has 0, 3 or 6 positives on this inventory.
* Three positives have only the alternating determinant. Invariance under diagonal rotations requires each name once. Interchanging two names with a compensating minus on one of them is an allowed rotation. Invariance requires opposite amplitudes on the two orders. The determinant obeys all rotations.
* The full preparation is a [six-colour singlet](collective.md#exact-results-without-a-last-count). Every visit preserves that property. Thus a cut with positives on only one side always qualifies if there is at least one occupied place on the other. A 3 + 3 division qualifies precisely on the single ray D of two determinants on ranks 123 and 456.

This gives two binary questions. Resolve occupancy separately from electric charge and keep colour names coherent.

1. **Any cut.** A weak first or last occupied rank gives a split. Otherwise ask D. There is always a cut after the third positive. At fixed layout every qualifying division uses the same determinant ray or allows the entire singlet sector. This also covers any finer division into contiguous singlets by grouping its members into two sides.
2. **Gap.** Require an interior vacancy. Let k count positives to its left. For k = 0 or 6 report a split. For k = 3 ask D. All other cases fail the split test.

The resulting projectors cover the full linear spans of the respective split alternatives, including coherent placements and cut choices. The criterion here concerns colour only. Either group may carry net electric charge. Overlapping or interleaved groups lie outside these spatial divisions.

**Why rank signs alone can fail.** Write C for a positive, 0 for the vacancy. Supply U0CCLCCLCC on N or U0CCLCCUCC on P. Give the colours the normalized [three-even ray](collective.md) for pairs 12, 34 and 56. Each triple of occupied ranks has the right charge arrangement and every sign passes. D fails. Yet a lone U stands across the vacancy from the entire colour singlet. Both split detectors catch it. The test permits this control in the full signed inventory. It is outside the low-line preparation.

## What survives the comparison?

On separate trials ask for the three [group tags T](mobile_nine.md#what-the-observers-can-repeat). In consecutive occupied triples require two positives per triple and an even exchange sign on each positive pair. T is orthogonal to D since D forces the first pair odd. B below requires only the two positives per triple. Misses score zero.

| Reading at any stop per original launch | N | P |
|---|---:|---:|
| Reject every cut | > .638 | > .592 |
| Also require T | > .370 | > .172 |
| With both end ranks positive, T minus half B | > .156 | > .069 |
| Reject a gap split | > .967 | > .972 |
| Also require T | > .534 | > .278 |

The excess test also rejects a classical choice of **any** two determinant triples at each layout. Within either triple a paired comparison must be odd. When every pair crosses, the [three-even rate](collective.md#which-alternatives-can-this-exclude) is one half. Coherent sums over interleaved assignments at fixed layout can evade this comparison.

## A price bound with the contacts still on

Use the [stationary duration comparison](steady_floor.md), omitting the same parked link from every reading on a given guide. Adding it back adds 1/3 on P and zero on N. The following price bounds require the signed sector with uniform coherent vacancy order among the zero-charge slots. A sharp occupancy measurement can take a later trial out of that sector. Compare means on fresh copies **before** any split measurement.

Let Q project onto the two lowest lines carried to the chosen offset, S onto a specified split alternative and b bound ‖SQ‖² from the terminal test. A unit input entirely in S has weight at most b in Q, by the same norm applied to the adjoint. Use the [N](steady_floor.md) and [P](../row_14/mobile_charge.md) lower bounds f₁ and f₃ on the first and third stationary prices. The mean F is at least f₃ − (f₃−f₁)b on that split. The argument needs no invariance of S under the release.

| Guide | f₁ | f₃ | Any-cut split | Gap split | Two-line ceiling |
|---|---:|---:|---:|---:|---:|
| N | 3.005 | 3.852 | > 3.545 | > 3.824 | < 3.069 |
| P | 3.123 | 3.218 | > 3.179 | > 3.215 | < 3.206 |

The P any-cut bound does not separate the second line. For a **mean alone** below the listed ceiling h the weight in Q is at least p = (f₃−h)/(f₃−f₁). For a gap split p > b. Resolving an input and its normalized split projection along Q and its complement bounds the split probability by

    [√(pb) + √((1−p)(1−b))]².

The two intervals of possible weights are disjoint, so their nearest endpoints maximize this overlap. A purification gives the same result for mixtures. This only gives < .199 on N and < .963 on P. The stronger terminal bounds use the actual two-line preparations. These comparisons do not measure the work of separating the groups.

## Ask again after a real record

Now use coherent binary measurements. Keep no copy of the address, group identity or cut within an answer. The price bounds above need not hold after recording. The following bounds include the disturbance.

* **Two arbitrary stops.** If the free probability of rejecting every cut is at least e at each stop, the joint probability of both rejections exceeds .048 on N and .020 on P. The normalized first success has overlap at least √e with the undisturbed reference. After the same free evolution the reference has overlap at least √e with its normalized second success. The triangle inequality for angles gives overlap at least 2e−1 between the two normalized directions. Thus the joint probability is at least e(2e−1)².
* **Twenty arbitrary stops.** The joint probability of rejecting a gap split every time exceeds .041 on N and .079 on P.
* **Four arbitrary stops, then three tags.** Reject a gap split four times, then require T and no gap split at a later stop. The joint probability exceeds .157 on N and .039 on P. In the direct test at counts 0, 1, 2, 3 then 4 the respective probabilities exceed **.519 and .271**. The simulation evolves each kept branch on all 12,600 directions without restoring the low preparation.

For the last two claims compare with the unmeasured release as in the [sharp-history argument](../row_04/sharp_history.md#an-arbitrarily-late-third-record). Let p be the joint probability of k gap rejections. The overlap lost to the recorded branches is at most √(kb)√(1−p), since the squared discarded norms sum to 1−p and the free split probability never exceeds b. Write t for the final free tag and no-gap probability, r for joint success including the earlier records. Splitting the remaining overlap along that final projector gives

    1 ≤ √(tr) + √((1−t)(p−r)) + √(kb(1−p))
      ≤ √(tr) + √((1−t+kb)(1−r)).

Use t = 1 for twenty records with no extra question. For r below the claimed floors the last expression increases with r and decreases with t throughout the allowed range. Substituting the displayed lower bounds on t and the candidate floors on r gives less than one. These are statements about the specified records. They do not exclude breakup between checks, finer measurements or a different charge partition.

## Precision

The frequencies in billionths use the [four input settings](steady_pair.md#why-the-bounds-have-no-last-sweep) at each offset. The checked two-column calibrations give the free subspace at all subsequent complete sweeps. Allow .00002 per compressed effect, including preparation, propagation and readout errors, and add these allowances in linear combinations. The tests check all 2,520 layouts on each guide and use the calibrated spectral margins on each source. No persistent hardware changes are assumed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_singlet_cuts"
~~~
