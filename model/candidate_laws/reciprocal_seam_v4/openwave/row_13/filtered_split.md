# Do the three tags and the price comparison survive three or four more filters?

**Yes, with a small reduction in guaranteed return.** On the same filtered preparation, the mean cost of the actual visits stays below **2.752** radians on every one of twenty free sweeps. Independent neutral determinant fragments need more than **2.84**. After all three even signs a calibrated receiver can recover an arbitrary private six-dimensional input with probability **.301 per released trial** at any known count from 0 through 80.

[Preparation and measurement](filtered_split.py) · [Worst banks](filtered_split.json) · [Checks](test_filtered_split.py) · [Unfiltered comparison and calibration](protected_split.md)

## One specified release

Use the same twelve holders from 1557806156 to 1557806862, signs, neutral sector K = 1, parked faces, zero exterior and four continuing records per sweep as in the [low preparation](protected_split.md#how-the-input-is-made). These are simulated follow-ups on release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

Starting from its six columns A, use three more identical balanced comparisons between the free sweep U and a matched bypass, retaining the yes port each time. With all path marks erased and the same supplied phase at every comparison, put

    Z = (I + exp(1.82 i) U)/2,     Y = Z³ A,     B = Y (Y†Y)⁻¹ᐟ².

The new launch is B. The three passes together have probability .930959 to .981593 on A. For a private input use the additional contraction √.930 (Y†Y)⁻¹ᐟ² on the six coefficients **before** A. It gives a common overall success of .930 for this extra preparation stage. Including the earlier .688 route gives .63984 per initial attempt. The filters and their clock costs belong to preparation. Counts below start at release. A common phase error changes Z.

A separate calculation combines four coherent flight arms with delays 0,1,2,3 sweeps, weights 1,3,3,1 divided by eight and phases 1.82 times the delay. Its polar factor agrees with B. Recording which of these four delays occurred, even without reading the record, gives only (1+9+9+1)/64 = 5/16 for the recombination before input correction.

## Why add one more pass?

B gives a [conserved comparison](whole_release.md) against the complete span of neutral determinant divisions at sweep boundaries. Changing only the receiver phase cannot make that one-sweep test work at every count on B. Here is a numerical counterexample for a sweep starting one count later.

Use an allowed split with a large real return at the shifted origin. The test selects a top numerical eigenvector of the compressed Hermitian quadrature at 1.82, then verifies its complex return by four native visits. Including the phase exp(1.82 i) gives z ≈ .960605833 − .005651288 i. On B let R = B†UB. Choose three normalized vectors using the least eigenvectors of Re(exp(iθ)R) at θ = 1.8202 and 1.8206, and the greatest at 1.82. Their complex returns in the same 1.82 convention form a triangle containing z with weights about .48994, .50843, .00163. The free returns transfer to the shifted origin by periodicity. Thus one mixture matches **both** port quadratures and every phase derived from them. This control applies to a coherent sum across cuts. A recorded choice of one cut is more restrictive.

The check places z over .00005 from each edge line. Absolute errors below .00002 in each complex return, including z, preserve containment by the support inequalities of the triangle. The exact matching weights can change. Even a pure input can match. On a support of rank r ≥ 2 the r² real Hermitian coordinates admit a nonzero perturbation preserving trace and both quadratures. Move to the first zero eigenvalue and repeat.

For the stronger control use the same Z once more and the isometry

    C = Z B (B† Z† Z B)⁻¹ᐟ².

Its final pass probability on B lies between .980262 and .997360. The corresponding input correction gives uniform conditional yield .980, or .6270432 through all preparation stages. This checks one additional filter. It does not assert optimality over preparations.

## Fresh copies at every stop

Use the [same detectors](protected_split.md#what-survives-release) with the return projector replaced by BB† or CC†. No reports intervene in a free trial. Test even signs on positive ranks 12, 34 and 56 together. The adjacency option requires neighbours within each pair. The return comparison follows the coherent tag on the same copy, keeping only one tag bit. Each probability counts every release.

| Reading | Three passes B | Four passes C |
|---|---:|---:|
| Static cost at every count 0…80 | < 2.592 | < 2.584 |
| Cost at actual visits on each complete sweep | < 2.752 | < 2.7424 |
| All even | > .797 | > .800 |
| All even with three adjacent pairs | > .082 | > .0827 |
| All even and return | > .301 | > .305 |
| Three adjacent even pairs and return | > .0052 | > .0052 |
| Both colour determinants at any positions | < .0023 | < .0023 |
| All even with six positives inside nine consecutive seats | > .007 | > .0073 |

The static and visited sums use **different copies and different timings**. The [independent floors](protected_split.md#calibration-independent-of-the-low-preparation) are 2.74 and 2.84 respectively under the stated calibration tolerance. The visited bound compares four local costs on the actual evolving inputs. These two means can change during motion.

The receipt saves the least favourable 36-probe bank for each comparison. The replay checks all 81 stops and twenty complete sweeps with the [integer test](protected_split.py) and 10⁻⁶ total absolute uncertainty per binary frequency. As before divide costs by 32. A lower bound c on tag and return allows a further supplied inverse filter to restore the input with probability c, assuming exact calibration of the complex map for that stop. The earlier .313 guarantee fails here. At count 77 the least joint rate for the three even signs and return is .301161 on B and .305160 on C. These are sensitivity requirements and simulated rates.

The nine-seat rate can be as small as .00714. The original sharp N/P launches have maximum squared projection below 2 × 10⁻⁹ onto B and 2.4 × 10⁻⁹ onto C. The comparison gives a persistent collective answer on this new distributed code. It leaves open the constituent identities of a localized nine and the energy of asymptotic escape.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.filtered_split"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_filtered_split"
~~~
