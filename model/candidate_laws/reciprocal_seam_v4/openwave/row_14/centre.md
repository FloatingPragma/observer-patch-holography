# Where is the charge around the measured centre of the nine?

**On the twelve-holder release, observers measure positive mean charge inside the neutral nine and negative mean charge outside.** At both counts 52 and 64 this holds for radii one through five enrolled links for any choice of which upper to omit based only on the locations of the vacancies and uppers. It holds at all six nontrivial integer radii with a fair choice. The centre is the mean location of the nine occupied reports, with equal weight per report.

On the leading nine after any N launch the first three shells individually have positive mean charge and the next three have negative mean charge. The equally mixed N preparation starts at zero in every shell. The late comparison includes misses as zero and the same profile can arise after a change of companion.

[Recorded predictions](centre.json) · [Calculation](centre.py) · [Boundary readings and integer checks](test_centre.py) · [Same signed release](../row_13/escape.md) · [Pair-distance detector](fragment_shape.md)

## Why measure this independently?

Consider the allowed terminal word UCCCCLCC00LU, with positions numbered from zero. Each C reads +1/3, L reads −1, U is a neutral upper and 0 a vacancy. Omit the final U. The nine pair-distance readings at ranges one through nine have positive numerators 5, 8, 11, 12, 7, 8, 7, 5, 3 in units of 1/27 e. Yet the mean position is 38/9, enclosing C and L within one link. Their charge is **−2/3 e**. This control checks the detectors. It claims no frequency for that word. The measured-centre result needs its own test on the actual launches.

## One comparison

Use the [same twelve observers, four matchings and six signed source columns](../row_13/escape.md#one-launch-and-one-release). The first and last holders are 1557806156 and 1557806862. The central two are 1557804864 and 1557804352. The receipt pins the route, manifest and [earlier bank](fragment_shape.json). Release `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the route and priorities. The trials are simulated follow-ups. Holders count their continuing records from release, including waits, and compare terminal reports after 13 or 16 complete sweeps on fresh copies.

The ten occupied reports always include two U. Exclude one U, leaving six C, two L and one U. Let x be the mean of their nine holder indices. In the primary comparison determine x before using the signs on the charged reports. At each integer r from 1 to 6, difference the electric readings on the cuts immediately outside the interval [x−r,x+r], clipping at the path ends. This equals the signed sum over the included sites. The omitted U carries zero charge. At r = 7 all nine are covered even at the widest possible separation. At each aperture the complementary charge is exactly the negative of the interior charge.

A uniform zero source gives zero. Keeping all occupied positions and both U fixed while uniformly reassigning the six C and two L also gives zero mean at each range for any sign-blind omission. Both controls preserve the centre rule. Enrolled links are the detector's ruler. Equal occupancy weights are a reference choice. No mass weighting, metres or inferred three-dimensional radius enter.

| Radius | Fair choice at 52 | Fair choice at 64 | Up to 2:1 bias at 52 | Up to 2:1 bias at 64 |
|---:|---:|---:|---:|---:|
| 1 | .03118 | .04581 | −.01079 | .00359 |
| 2 | .06557 | .07609 | .02265 | .03281 |
| 3 | .09131 | .09636 | .04780 | .05220 |
| 4 | .09706 | .10004 | .05148 | .05394 |
| 5 | .07051 | .06450 | .02618 | .01896 |
| 6 | .01407 | .01156 | −.00289 | −.00543 |

Entries are minimum mean charges in e over all coherent launch amplitudes, hence bounds for mixtures. The bias columns allow even a choice based on the signed result, giving the less favourable value twice the weight on each record and optimizing each radius separately. For any such bias the aggregate core at radii two through five remains positive. A sign-dependent choice without a probability limit can reverse the mean. On N with the minority in the first triple at 64, choosing the lower reading every time gives −.05343 e at radius one. A charge-dependent assignment can bias even the permutation control.

Also test the **leading nine**. When the last occupied holder is U, drop that U and score the leading nine. Otherwise score zero. Counting all launches the means exceed .006 e at both stops at every radius one through five. The terminal U fractions agree with the independent pair-distance bank. This tests a specific terminal assignment and leaves the original partner untracked.

## Does each shell have a sign of its own?

Let Qᵣ be the enclosed reading above. The first shell includes the central site if present and all reports within one link. Its reading is Q₁. Subsequent shells return Qᵣ−Qᵣ₋₁. Include Q₇−Q₆ even though Q₇ is always zero. The leading nine lie in sites 0 through 10, so their maximum possible distance from their mean is (8×10−28)/9 < 6. Their seventh shell is empty.

**Start with a null.** Mix N_A, N_B and N_C equally without coherence between these three inputs. At release the tenth occupied holder always reads U, the centre is holder index 5 and every one of the first nine positions has probabilities 2/3 for C, 2/9 for L and 1/9 for U. The mean charge at each site is zero. Every leading shell therefore starts at zero. No population initially favouring positive central charge is needed for the later signal. This statement concerns the specified mixture, with the remaining within-column preparation still supplied.

The following intervals cover every superposition and mixture of the three N columns. They are **per launch in e**. The pass probabilities for a leading neutral nine span .18922–.21857 at count 52 and .19698–.21117 at count 64. A miss contributes zero. Dividing by the positive pass probability preserves signs.

| Shell | Leading N at 52 | Leading N at 64 | Equal N mixture at 64 |
|---|---:|---:|---:|
| 1 | [.011288, .016997] | [.012450, .017653] | .015544 |
| 2 | [.006185, .015772] | [.007674, .014381] | .011063 |
| 3 | [.004137, .007544] | [.003566, .006801] | .004946 |
| 4 | [−.006095, −.001141] | [−.006758, −.003117] | −.004821 |
| 5 | [−.021987, −.012727] | [−.020022, −.014058] | −.017856 |
| 6 | [−.011737, −.008168] | [−.010635, −.006304] | −.008876 |
| 7 | 0 | 0 | 0 |

The interval endpoints are rounded extrema, optimized separately for each shell. Under **fair omission** every N launch contributes a neutral nine. Shells one through three are again positive, shells five through seven negative. Shell four spans −.009636 to +.019906 at 52 and −.011061 to +.004741 at 64. Thus the inner and outer signs survive removal of the terminal gate, with an uncertain transition radius.

**Control with P launches.** P begins with a positive nine and a balancing L. A final U still selects a *neutral* leading nine. At 52 the fourth shell of this control spans −.012610 to +.000044. At 64 all six nonempty shells have the same signs as on N. These signs alone cannot distinguish the input classes.

On a separate tally a final L identifies a leading nine with net +1. The [earlier terminal bank](fragment_shape.json) gives a probability below .281 on N and above .309 on P at both stops when the three minority amplitudes sum to zero within each class. This covers the [strict pair choices](../../research/common_source/README.md). The unrestricted ranges overlap, for example [.14742,.31724] on N and [.26726,.50728] on P at 64. Even in the restricted test this separates launch statistics. An individual final charge does not certify that the original nine survived.

## Can any sign-blind assignment reverse the reading?

Allow any randomized or deterministic choice from the observed locations of the two U and the two vacancies. There are 2,970 layouts, each with 28 possible assignments of signs. For each layout g sum its terminal probability forms on the six launches, weighted by half the difference between omitting the left and the right U. Call this matrix D_g. Let A be the form of the fair reading over all layouts. The protocol gives

    A + Σ_g s_g D_g,      −1 ≤ s_g ≤ 1,

where the probability of omitting the left U is (1+s_g)/2. For any invertible Y the positive matrix

    B_g = Y | Y⁻¹ D_g Y⁻† | Y†

dominates both D_g and −D_g by congruence. The absolute value replaces each eigenvalue by its magnitude. If |s_g| ≤ a, use the least eigenvalue of A − a Σ_g B_g as a lower bound for every launch and every allowed choice. Take Y equal to the identity or the positive square root of A and keep the better lower bound. The second choice puts the fair reading in units where it is the identity. We added it after the first bound failed to settle radius one at count 52.

With unrestricted sign-blind selection (a = 1) the computed lower bound exceeds **.005 e** for radii one through five on both stops. At radius six, always omitting the right U admits a coherent input giving a mean below −.002 e at each stop. With sign-blind odds limited to two to one (a = 1/3) the lower bound exceeds .005 e at all six radii.

## What is checked

The 36 launch means for each named detector use the [same reconstruction](fragment_shape.md#precision-and-checks). Exact integer tests on the rounded banks give lower bounds of .011 e for the fair choice at all six radii, .006 e for leading-nine contributions at radii one through five and .018 e for arbitrary two-to-one bias at radii two through five. A simultaneous error ε in each launch mean costs less than 16ε uniformly. For example .0003 e per mean would preserve those three signs.

For each N and P shell with a definite nonzero sign above, subtract the adjacent rounded banks, apply the sign, restrict to its three columns and test all three leading principal minors after subtracting .001 e times the identity. The shell signs clear this margin. Two aperture means with error ε each give operator error at most 2(1+4√2)ε on three inputs. An error of .00005 e per mean would suffice. The +1 comparison uses the two differences of consecutive input columns as a basis for the zero-sum plane, pulling back the whole inequality before checking both minors.

The unrestricted layout bounds are numerical and require more than the 36 aggregate fair readings. To reproduce them, keep each layout's contribution to the half-difference in the same set of launches. Compare against the calculation using all terminal words. If the fair means and each of the 2,970 layout contributions agree within ε, the lower bound can decrease by at most 16(1+2970a)ε by the triangle inequality. This is a sensitivity estimate. The receipt gives no counting precision or formal propagation error enclosure.

These comparisons resolve a signed central profile on this prepared source. The [negative sign on minimum-price fragments](fragment_shape.md#remove-filters-one-at-a-time) uses a separate selection and a charged-rank ruler. The new measurements establish neither an intact neutral baryon at those stops nor a common rest-mass ordering with its positive partner. A completed row would have to connect those readings to the same identified bodies.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.centre" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_centre"
~~~

Omit `--mounted` to use the deposited route.
