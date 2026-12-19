# How far can an observer see?

**Homes 0 and 319 both record a stronger response later.** Each
can use the shared journal to resolve a growing reach. In the first
window none of four angular bands reaches half height. By lags
32–35 three bands do. Their own meters alone cannot resolve all
four boundaries.

**The simplest conversion of this growth into stretching distances
fails.** On each of eight check spheres, the response is easier to
predict if distances between a fixed pair stay constant than if
they grow as the cube root of the observer's record count.

[Receivers and code](growing_view.py) · [All comparisons](growing_view.json)
· [Sky and distance code](early_sky.py) · [Data comparisons](early_sky.json)
· [Independent checks](test_growing_view.py) · [Spindle](README.md)

![Response spreads through four bands in the Spindle records. The inverse-distance reading stays almost level through the measured microwave peak.](growing_view.png)

The two panels test different claims. A measurement on the left
would predict a measurement on the right only with a rule that
turns the local response into radiation reaching a detector today.
That rule remains open.

## 1 · Which records belong to the view?

Use the four original L2 [settlements](manifest.json) and eight
[check settlements](clock_replica/manifest.json). Each is a
complete 320-home Spindle sphere. Reopen both deliveries on each,
check all three files against their pinned manifest, replay
the active commits and both seals, and verify settlement and
agreement. [The receiver](clock_trial.py) omits the random seed.
There is no new forward simulation here. The split is retrospective.
The existing [clock trial](CLOCK_TRIAL.md) used the same archives.

One local write imports the three neighbouring journals through
their **previous** versions. Start with the observer's first
active measurement at version 1. Count the different origins
whose first measurement enters the ancestry of version k. Also
count distinct pairs of origin and active version in that ancestry.
For relay distance d from the observer, a home contributes one
origin if d is below k, and max(0, k − d) pairs. This follows
by induction since each import takes one more version. Initial
roots are excluded. A pair can contain many correlated readings.

| Active version | Origins at 0 | Origins at 319 | Pairs at 0 | Pairs at 319 |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 4 | 18 | 19 | 33 | 34 |
| 8 | 76 | 82 | 238 | 257 |
| 12 | 160 | 172 | 752 | 804 |
| 16 | 244 | 262 | 1,602 | 1,723 |
| 20 | 302 | 313 | 2,735 | 2,909 |
| 24 | 320 | 320 | 4,000 | 4,188 |

Each receiver can reconstruct those dependencies **after delivery**.
The stored commitments establish ancestry. They do not demonstrate
that a receiver could read every earlier payload during repair.

The final delivery has its own local count. Starting at the last
active write, the distinct origin packets reach 320 after 23
delivery writes at 0 and 21 at 319. The saved results include
the cumulative number of actual hand signs in those packets.
The reader matches duplicate pairs of first meter readings without
passing seam IDs to the matcher, checks the matches against
the parents, and verifies the predicted arrival counts against
the sealed delivery replay. This is a check of the recording
protocol. The packet layout already assigns a shared meter to
both neighbours. All twelve runs use the same layout.

A count of earlier versions can grow like the cube of the number
of writes on a surface. If distinct origins grow quadratically,
summing the counts over writes gives that cube. This alone
cannot distinguish spatial depth from repeated observations.

## 2a · What do the receivers measure?

Use [the compensated decisions and meter calibration](SPREAD_TIME.md).
A decision and its allowed reversal leave the later transactions
unchanged after compensation. Their two predicted loop responses
set an analyser direction. The projection of the **recorded** four
quadratures onto that direction supplies the answer. The comparison
uses disclosed settings, including the decision, and excludes both
incident meters. The transverse projection checks the analyser.
The Spindle hand signs do not enter this analogue response. The same
analogue measurements occur on Loom for the matched preparations.

Number the first loop reading after the decision as lag 0. Take
the same 66 decisions with 40 following labels through active write
56 on six of the eight check spheres. Two stop too soon. Hold
the launches and meters fixed across windows. The following uses
only each receiver's own three meters with the shared settings.
The wider early and late windows are a follow-up to the less
precise four-band test.

| Home | Lags 12–19 | Lags 32–39 | Change ± noise SD | Transverse change ± noise SD |
|---|---:|---:|---:|---:|
| 0 | 0.077 | 0.300 | +0.223 ± 0.072 | +0.157 ± 0.126 |
| 319 | 0.083 | 0.549 | +0.467 ± 0.075 | −0.061 ± 0.123 |

Each row compares 1,560 pairs of projected readings. Several
decisions reuse a physical meter. For each original four-component
reading, sum its signed projection vectors first. Three times the
sum of their squared lengths is the variance of a linear comparison
under the calibrated independent meter noise. This uncertainty
conditions on the disclosed settings and fixed training fit.
It omits calibration error, variation between spheres and selection
of the analysis. The two copies of the shared records count once.

## 2b · How much of the sky responds?

Use the three [slow directions](../unison_loom/carrier.py) of the
delivered layout, normalized at each corner. For each launch take
the smaller chord to either endpoint. A rotation changes no score.
Bin the chords at 0, 0.5, 1, 1.5 and 2. These are proposed angular
distances. Neither a supplied round chart nor a cosmological
expansion law enters the directions.

Use half the fitted constant-chord amplitude, 0.334401, as a
threshold. The lower bound counts consecutive bands from the near
end whose means clear it. The upper bound removes consecutive
bands from the far end whose means fall below it. Use simultaneous
95% Gaussian noise intervals for 84 means across all three
apertures, seven windows and four bands by the union bound.
The score is discrete. It says nothing about every point inside
a band. It need not increase.

| Lag window | Bands above threshold, shared | Fraction of a ball if chord gives radius |
|---|---:|---:|
| 12–15 | 0 | 0 |
| 16–19 | 0–1 | 0–1.56% |
| 20–23 | 0–2 | 0–12.50% |
| 24–27 | 2 | 12.50% |
| 28–31 | 2–3 | 12.50–42.19% |
| 32–35 | 3 | 42.19% |
| 36–39 | 3–4 | 42.19–100% |

The last column assigns radius fraction b/4 to b bands and
cubes it for a filled Euclidean ball. This is a conditional
display convention. The same angular data work on a surface.
The measurement tracks how far a response develops **after a
launch**. It does not measure how a cosmic horizon changes with
the age of the observer. An observer's own first entry supplies
a local origin only.

### Are the same separations changing at later launches?

Fit a smooth rise to the four original histories. At lag t use
amplitude A times the logistic function of (t − b − s d)/w.
Fit A, latency b, width w and delay coefficient s by squared
error. Hold those parameters fixed on the other eight histories
with 152 launches and 58,107 distinct loop reports. Use all
eligible launches with at least 20 following labels, up to 40
per launch through label 56. Respect the local support bound.
The model predicts a conditional meter mean.

| Distance or timing model | Extra squared error against fixed chord | Noise SD |
|---|---:|---:|
| Lag alone | +13,089 | 467 |
| Fixed angular arc | −110 | 57 |
| Chord with three free delay coefficients | +2 | 27 |
| Chord scaled by origins at 0 | +7,809 | 375 |
| Chord scaled by origins at 319 | +7,795 | 373 |
| Chord scaled by pairs at 0 | +9,949 | 422 |
| Chord scaled by pairs at 319 | +9,954 | 422 |

The three free coefficients are 14.18, 14.59 and 13.68 writes
per chord unit at launch labels 1–8, 9–16 and later. The four
count models multiply the chord by the cube root of the ratio
of the count at launch to its value at write 24. They freeze
that distance during the response. Every one loses on all
eight histories. A rise of the same form also predicts the
transverse control worse than zero on every history.

The clocks are origin write labels aligned by the service protocol.
Equal physical periods across homes, a light-speed interpretation
of the response, independent radial distances, and cosmological
redshift are all open. The [hand and optical comparison](CLOCK_TRIAL.md)
tests extra clock hypotheses. A law that makes more sources visible
can leave each old separation fixed.

## 2b · What would a human observer measure today?

The objective is to predict our measurements. The next two
comparisons use released observations. Neither assumes a de Sitter
vacuum or fits ΛCDM parameters. Both use a proposed conversion from
records to physical readings. The successful comparisons alone
cannot establish those conversions.

### Microwave temperature

Use one contrast per home. Take the opening load less one, the
opening minus final load, or the final load less one. Obtain a
unit direction for each home by normalizing the sum of the three
corner directions above. For each of the twelve histories compute

$$
W_\ell=\frac{\sum_{ij} q_i q_j P_\ell(n_i\cdot n_j)}{320(2/7)}.
$$

The two receivers agree on these records. The twelve spheres are
the units for the reported standard errors. The opening distribution
in [the preparation](../unison_loom/law.py) has independent contrasts
of mean zero and variance 2/7. Thus its expected W is one at every
multipole since only diagonal terms survive. This part is supplied
at initialization. The changes over settlement and the final loads
are separate readings. We restrict the finite comparison to ℓ = 2–8,
a small set of angular modes on 320 directions.

Assume the potential at a direction weights each contrast by
inverse chord distance on a unit shell. The spherical harmonic
coefficient of that kernel is proportional to 1/(2ℓ+1) by the
Legendre expansion of the Newton potential. Squaring and multiplying
by ℓ(ℓ+1) gives the template for temperature power

$$
D_\ell=A W_\ell[1-(2\ell+1)^{-2}].
$$

This also assumes a linear temperature response with a common gain
and no subsequent changes in the shape. No calibrated temperature
has been recovered from Spindle. A different source, propagation
or detector could give a different sky.

| Source | Multipoles | Fitted gain in µK² | Fraction of simulated skies with at least this discrepancy |
|---|---|---:|---:|
| Twelve measured openings, mean power | 2–8 | 814 | 0.265 |
| Net changes over settlement, mean power | 2–8 | 774 | 0.229 |
| Final loads, mean power | 2–8 | 10,010 | 0.410 |
| Independent opening expectation | 2–29 | 833 | 0.811 |
| Independent expectation with direct readout | 2–29 | Free | 0 of 20,000 |
| Power proportional to 1/[ℓ(ℓ+1)] | 2–29 | Free | 0 of 20,000 |

For each template, fit one gain by averaging measured power divided
by the template with weights ν = 0.86(2ℓ+1). Sum ν times
(x − 1 − log x) for the ratio x of measured to fitted power.
Repeat the fit on 20,000 skies with independent ratios distributed
as chi-squared with ν degrees of freedom divided by ν. The direct
readout uses power proportional to ℓ(ℓ+1). This rough comparison
holds the templates fixed, omits their sampling uncertainty and
approximates the sky mask. It cannot replace the
[Planck likelihood](https://arxiv.org/abs/1907.12875).
The data were already public. Multiple sources survive this weak
test when each gets its own amplitude.

**An independent scale checks the shape.** Carry the analytic
expectation with gain 833 through the acoustic region unchanged.
At effective multipoles 225.16 and 404.87 it predicts 833 and
833 µK². Planck measures 5,793 ± 87 and 1,753 ± 21 µK².
The observed ratio is 3.30 against a prediction of 1.00.
Changing the gain cannot fix it. This rejects the unchanged
extrapolation. Neither of those multipoles was reconstructed
on a 320-home sphere.

[Planck full temperature release](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-full_R3.01.txt)
· [First two columns for ℓ = 2–29](planck_large_angles.txt)
· [Planck binned release](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-binned_R3.01.txt)
· [Archived bins](../../../code/cosmology/cold_dilution/native_boundary/planck_tt.dat)

### Distance and volume from the galaxy pattern

A late observer sees a pattern associated with the early acoustic
scale. Take the six paired transverse M and radial H distances
from [DESI DR2](https://arxiv.org/abs/2503.14738). Here H denotes
the reported distance D_H divided by the ruler, **not** a Hubble
rate. Assume the same ruler in all directions. The data are
compressed distance estimates with survey and reconstruction
assumptions. No absolute ruler length enters.

For an observer-centred flat three-dimensional reading, use radial
distance M(z) in ruler units and two sky angles. Then dM/dz = H.
Interpolate H linearly between the six redshifts. Predict each
change in M from the two radial readings alone. Use the full
released covariance of the linear differences, including
correlations between radial and transverse data. The five residuals
give a quadratic discrepancy of **2.72**. The interpolation has
no additional error allowance. This is an empirical consistency
test of the chart. Spindle has yet to predict H.

| Redshift | Transverse M | Radial H | Volume per steradian per unit redshift, in cubes of the ruler |
|---:|---:|---:|---:|
| 0.510 | 13.59 | 21.86 | 4,036 ± 96 |
| 0.706 | 17.35 | 19.46 | 5,857 ± 123 |
| 0.934 | 21.58 | 17.64 | 8,212 ± 126 |
| 1.321 | 27.60 | 14.18 | 10,799 ± 243 |
| 1.484 | 30.51 | 12.82 | 11,932 ± 552 |
| 2.330 | 38.99 | 8.63 | 13,121 ± 323 |

The volume element M²H uses first-order propagated errors. These
are shells seen **today** at different redshifts. They do not
measure an observer's change in survey volume over their lifetime.

**Test a proposed clock rule.** In a locally planar, unsaturated
survey, new origins per round can grow linearly in round count k.
Steady repeats per visible origin add a quadratic term. Suppose
ticks per round are n(k) = αk + βk² with nonnegative coefficients.
Assume fixed spectral periods in these ticks, one propagation step
per round, a common rate history for corresponding sources, and
transverse distance proportional to rounds of lookback. Set
n(today) = 1. Then redshift z selects n = 1/(1+z), and

$$
M(z)\ \propto\ \int_{1/(1+z)}^1
\frac{du}{\sqrt{\alpha^2+4\beta u}}.
$$

For the ratio M(2.33)/M(0.51), the numerator includes an extra
lower interval of u. Relative to a constant integrand the weight
increases towards this interval. Relative to the pure quadratic
case the weight is proportional to the increasing function
√[u/(α²+4βu)]. These two comparisons bound the ratio for
**every** mixture by 2.072 and 2.427. The measured ratio is
**2.869 ± 0.053**. Even the linear contrast M(2.33) minus
2.427365 times M(0.51) is positive by 6.007 ± 0.671 ruler units.
The assumptions fail together. The measurement does not single
out which link fails. Counting arrivals as clock ticks is an
additional hypothesis on Spindle.

**[A test with no chosen count law](SKY_SHAPE.md).** Keep the
flat chart and one ruler. The transverse reading at 0.934 lies
3.081 ± 0.510 rulers below what convexity of the radial
response per unit log redshift requires from the radial
readings at 0.934 and 2.33. This tests all fifteen pairs
and bounds the required change in the chart. The same six
pairs still allow opposite local slopes between observations.

[DESI data and covariance](https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2)
· [Earlier distance analysis](../../../code/cosmology/public_sky/README.md)
· [OPH cosmology papers](../../../cosmology/README.md)

## Which measurement could connect the comparisons?

Follow repeated, identifiable emissions on the same law. Measure
the source period on its own hand and the receiver's period for the
same sequence. Use a second frequency to check whether both shift
by the same factor. Compare that factor with an independently
measured angular size or return delay of the same source. The
meter rise alone gives neither a spectral line nor a clock ratio.
A theory of the early sky must also predict how the measured
source changes on the way to the temperature and polarization
detectors. Keep the acoustic height ratios as tests of that step.

## Replay

From the repository root with the pinned dependencies, run

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.growing_view"
python -B -m "$p.early_sky"
python -B -m "$p.view_figure"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_growing_view.py
~~~

The figure uses Matplotlib. The two result files list the input
digests. The checks include a direct spherical harmonic sum, a
recursive journal walk, the covariance of reused meter readings
and a damaged contact.
