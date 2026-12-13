# Can an observer read the conserved cost of all four motions?

**Yes, using fresh copies, a calibrated preparation family and one extra comparison.** Passive reports at any one holder leave different costs indistinguishable. A second holder can supply the missing frequency. Alternatively the first holder can apply one local phase pulse before release. Either method recovers all fifteen real parameters that predict terminal comparisons in the [four low lines](../row_13/steady_floor.md). No single report identifies a particle.

[Raw simulated rates](local_band.json) · [Native visits](local_band.py) · [Tests and inversion](test_local_band.py) · [Limits of a single trial](../row_14/partition_charge.md) · [Clock conversion](affine_clock.md)

Keep the ten occupied holders 1557806147 through 1557806862, fixed exterior, parked faces and every write. The Level 202 radius 7,904 wiring is from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Each holder counts four continuing records including waits per sweep. This is a supplied simulation on that path. The holders read upper, lower or positive colour from the local difference of electric fluxes, respectively zero, −3 or +1 in thirds. Stop once on each fresh launch. Pulsed trials retain all outcomes. Different appointments use identically prepared copies.

## Why waiting cannot suffice

Consider one of the four sweep lines. Cut any one link. Each side conserves its total number of uppers except during the single visit to that link per sweep. The distribution of that number repeats at sweep boundaries, so even the crossing visit must leave its mean unchanged. The same holds for lowers. Subtract the two bordering prefix means to get each holder's probabilities. They stay constant at every count on each line. This argument also works on a tree with each edge visited once per period, by subtracting the means on child subtrees.

For one **fixed** holder, passive ternary reports thus give at most two independent linear constraints on the three free populations of a stationary mixture. They leave an ambiguity even with arbitrarily many stops. In order of increasing cost take the following approximate mixtures for the centre, holder 1557804352.

| Mixture | A | B | C | D | Upper | Lower | Conserved F |
|---|---:|---:|---:|---:|---:|---:|---:|
| X | 0 | .46030933 | 0 | .53969067 | .21036246 | .18347100 | 3.519630 |
| Y | .35468955 | 0 | .64531045 | 0 | .21036246 | .18347100 | 3.552258 |

The exact mixtures normalize the positive and negative parts of a null vector of the three rows consisting of ones, upper rates and lower rates. At **every** holder separately this construction gives indistinguishable mixtures with cost difference above .029. To check robustness let v be a unit null vector, p the four stationary prices and C these three rows. Direct evaluation gives smallest nonzero singular value above .0162 and |p·v| above .0319 in all ten cases. With each rate in error by at most 10⁻⁵ the true unit null vector differs by at most 4 × 10⁻⁵/.0162 up to sign. Project onto the measured row space to bound the sine, then multiply by √2. Subtracting the common price leaves norm below .844. Allow another .0002 for the price vector. Normalizing the two halves can only increase the gap because the positive part of a zero-sum unit vector in four dimensions sums to at most one.

## Two minimal designs

At 1557804352 ask for upper at counts 0, 20, …, 240 and lower at release. These fourteen binary frequencies have rank fourteen. For the fifteenth use either of the following.

* **One active observer.** On separate copies give the upper alternative at 1557804352 the factor −i at release. Ask that holder for upper at count eight. The local phase is a supplied apparatus setting. Propagate through all 6,300 coordinates after the pulse, allowing departures from the four lines.
* **Two passive observers.** Instead ask the far end, 1557806862, for lower at count 251. The receivers need no pulse. Agreement on their respective record counts suffices.

For X and Y the active comparison gives .183564 and .207178. The passive end gives .148986 and .118935. Reversing the phase to +i gives .198072 and .198267. Thus the sign of the response to opposite pulses changes between two preparations with the very same local charge frequencies. The interaction coefficients are unchanged. This is a control on interpreting probe responses for [row 23](../row_23/README.md).

For each comparison calibrate the four line inputs plus the normalized sums of each pair with relative phases 1 and i. If the two separate rates are a and b and the two sum rates are x and y, the off-diagonal element of the effect H is x−c−i(y−c) with c=(a+b)/2. The first sixteen entries of each receipt row are these calibration rates, in billionths. The last is a separate launch.

Write the four-dimensional preparation matrix ρ in terms of the first three populations and the real and imaginary parts of its six upper off-diagonals. Use unit trace to eliminate the last population. Subtract H₄₄ from each frequency. The remaining row of the linear system has the corresponding three diagonal differences, twice the real and twice the imaginary parts of the six off-diagonals. The smallest singular value exceeds .00812 for the active design and .00525 for the passive one. A probability error ε perturbs this matrix by at most √(15(3×2²+12×4²)) ε. Fifteen scalar binary rates are minimal among fixed linear comparisons on arbitrary four-line mixtures, since an interior mixture admits small changes along any missing direction. The calibration and number of copies are additional resources. The schedules were explored on the model.

## A source action and a separate prediction

For line multipliers exp(−iqⱼ) of the [ordered visits](../row_13/steady_floor.md), a finite action for the free motion uses the Lagrangian

    L = (i/2)(a† da/ds − (da†/ds) a) − Σⱼ (qⱼ − q₄)|aⱼ|².

Its solutions at integer sweep counts s reproduce the four phases up to a common phase. Use the original ordered prefix for intermediate offsets. The source calculation predicts all thirteen passive upper effects from the release effect within 10⁻⁸ on the numerical bank. It predicts the last lower effect using 62 sweeps and three visits. A scalar shift, whole turns and interpolation between visits remain ambiguous. The pulsed response uses the full motion. The free four-line action alone need not predict a pulse.

On the separate input proportional to (1, −2+i, 2i, 1−2i), the active design predicts the other end's count-251 lower rate **.099899405**. Direct propagation gives **.099899402**. The passive design predicts the −i and +i trials at **.124390822** and **.161278158**. Direct propagation gives **.124390820** and **.161278157**. These checks withhold the input's target rates. The instruments are calibrated. Both methods recover the stationary duration comparison **F = 3.552015** in radians per four-count sweep.

For a target row h in the same coordinates and measured calibration matrix M, propagate errors with w solving Mᵀw = h. If every calibration and input rate has error at most ε, the residual per comparison is below 11ε by the Hermitian row-sum bound (1+6√2)ε plus ε for the input. Thus a held rate differs by at most 11ε(1+‖w‖₁) including its own calibration and measurement. The tested norms are below 24.64 for the end reading and 19.15 for the pulses. At ε = 10⁻⁵ the comparisons have tolerances below .00283 and .00222. For F use 11ε‖w‖₁ plus .0001 for the prices. Norms below 39.05 and 58.43 give tolerances .00440 and .00653. These conditional tolerances presume calibrated identical preparations and detection. The receipt contains deterministic probabilities.

F compares the full ten-holder preparation. [A change of clock scale](affine_clock.md) does not generally make it generate the measured phases. No isolated rest energy, SI time or spacetime action follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_band"
~~~
