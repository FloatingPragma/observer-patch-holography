# Can screen geometry imitate a frequency gap?

A fit to two angular bands in Unison Spindle gives a
positive intercept in squared frequency. A formula with
no added constant reproduces that intercept to within 1%
on the L2 layout. On 48 fresh settlements the finite
formula also passes the two higher degrees that the
earlier fits miss.
On 24 separate settlements adding the full intercept
again fails with fixed electric coupling and survives
when the coupling changes too. The final law has not
been found.

[Design](DESIGN.md) · [Prediction](spatial.py)
· [Field comparison](bands.py) · [Measured impulse](impulse.py)
· [Results](report.json) · [Checks](test_spectroscopy.py)

## 2a · What the two homes can compare

After settlement homes 0 and 319 each recover the transfers
and the meter records. Count each shared observation once.
Use the [same angular reader](../CENTRED.md) on 320-home
spheres. The three measurements are the opening electric
average, a magnetic combination of loop readings and the
closing electric reading. Apply the same angular projections
to all candidate descriptions. A local report supplies the
sampling interval \(h=1/3\) in the field convention. This
convention gives no physical second.

Test the eight archived L2 clock checks through settlement.
Their layout spectra and the errors of two earlier
descriptions informed the calculation. The separate test
uses 48 fresh preparations through local report 24 or
settlement. The [prediction and test](DESIGN.md) were
fixed at `f602ba481` before starting those runs. Both laws
use the same bookings. Each repair and field history agrees
byte for byte between Spindle and Loom. The hands supply a
separate test of the two laws below.

## A frequency prediction from two finer charts

Write \(t=4^{-L}\) for squared spacing on an edge-one
icosahedral chart. This is a geometric input. Use the
[angular spectra](../../unison_loom/facets.json) from two
numerical subdivisions of the chart. These are geometric
calculations. No observations at the finer levels enter.
Work separately on the sectors of dimensions 3, 5, 3, 4,
5 and 4 in increasing order. The middle two make up
degree three and the last two degree four.

For each sector draw the line \(u+bt\) through the two
normalized eigenvalues at \(a=4^{-4}\) and \(d=4^{-5}\).
The finite prediction at \(t=1/16\) is

\[
 k^2=\frac{3t}{2}
 \left[u+bt+\frac{u^3}{576}(t-a)(t-d)\right],\qquad
 \omega=\frac{2}{h}\arcsin(hk/2).
\]

Use the branch below half the sampling frequency.
Zero input eigenvalues would give zero. The constant
angular mode has no normalized electric projection here.
The test gives no direct observation of that mode.

Why this correction? In a flat triangular patch take a
wave of squared wavenumber \(u\). For the six directions
let \(\theta\) measure the angle to the wave. Average
\(\sum [1-\cos(\sqrt{tu}\cos\theta)]\) over wave directions.
The averages of the second, fourth and sixth powers of
cosine are \(1/2,3/8,5/16\). The expansion is

\[
 \tfrac32 tu-\tfrac{3}{32}t^2u^2+\tfrac1{384}t^3u^3
 +O((tu)^4).
\]

After division by \(3t/2\), the quadratic coefficient is
\(u^3/576\). Retain that coefficient while passing through
both calculated chart values. This approximation keeps a
different measured geometric slope for each sector. The
directional average omits the anisotropy of the sixth
power and gives no error bound at the twelve exceptional
vertices. The meter readings test the approximation.

The usual two-band fit uses
\(\omega_\ell^2=M^2+c^2\ell(\ell+1)\), so
\(M^2=(3\omega_1^2-\omega_2^2)/2\).
The target layout gives 0.008234. The finite formula gives
0.008297. The leading term alone gives −0.000824 and
the straight line gives 0.008469. These numbers come from
angular eigenvalues. They show how an apparent gap can
arise without a particle identification.

## Four tests with a specified source

The [drive reader](drive.py) supplies only the layout,
first opening differences and signed transfers to the
[Collider calculation](drive.mjs). It uses the two laws'
shared link rule. It sends no seed, signs, magnetic readings,
opening averages or closing readings. Use the calculated
nonlinear polarization unchanged for each frequency
proposal. The polarization and detector basis depend on
the target layout. Only the finite formula for the gains
is independent of its measured eigenvalues.

Use the [conditional Gaussian score](../../unison_loom/RELATIVITY.md#a-check-beyond-the-two-calibration-bands)
with the earlier pointer covariance at action 0.000109.
For a proposed mean and the given covariance, the total
squared whitened residual has a chi-square law. Its component
\(Z\) along the difference toward the native mean is standard
normal. The distance between the means in those units gives
the expected separation. Reject the finite proposal if any
of the four upper chi-square tails or two-sided normal tails
is below 0.00125. The second and fourth bands can share
noise. This union bound needs no independence across degrees.
The classical, round and other controls reuse the readings.

The eight earlier checks give the following comparison.
The signed residual for degree three returns to 18.40
under the round formula and 6.84 under the earlier
subdivision 5 formula, reproducing the [published
numbers](../CENTRED.md#a-predictive-limit).

| Angular degree | Readings | Finite χ² | Finite Z | Round Z | Subdivision 5 Z |
|---|---:|---:|---:|---:|---:|
| 1 | 5,553 | 5,552.66 | 0.93 | calibrated | calibrated |
| 2 | 9,255 | 9,171.60 | −0.20 | calibrated | calibrated |
| 3 | 12,957 | 12,896.21 | −0.88 | 18.40 | 6.84 |
| 4 | 16,659 | 16,854.06 | 0.05 | 18.79 | 16.16 |

The fresh runs supply 1,117 reports. Four stop before
report 24. Across **80,424 projected readings** all eight
tests of the finite prediction pass the stated cut.

| Degree | Readings | Finite χ² | Upper tail | Finite Z | Separation | Round Z | Subdivision 5 Z |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10,053 | 10,258.68 | 0.074 | 0.32 | 0.075 | calibrated | calibrated |
| 2 | 16,755 | 16,798.60 | 0.405 | −0.84 | 0.126 | calibrated | calibrated |
| 3 | 23,457 | 23,594.17 | 0.263 | 1.68 | 0.315 | 10.56 | 5.36 |
| 4 | 30,159 | 30,084.17 | 0.619 | −1.22 | 0.329 | 16.63 | 14.33 |

The leading chart term gives Z of 14.55 and 31.54 in the
last two bands. Linear continuation alone gives 0.98 and
2.97. It survives the same cut. Zero action with the finite
formula also passes. The detector has little power to
separate the finite formula from the discrete conditional
mean at any of the four degrees. The test identifies
neither the precise correction nor a quantum origin.

**Arithmetic matters over long histories.** Across both
sets the standalone and independent Python drive agree
within \(9.3\times10^{-12}\) per projected polarization
component through report 24 or settlement. On L2-111093 a
local Python replay differs by as much as 6.64 through
report 166. Host arithmetic gives 17.82 and 18.25 for
the archived round third-band Z on two machines. The
standalone calculation reproduces 18.40. Its direct
projection and its oscillator response agree within
\(1.4\times10^{-13}\) throughout the eight histories.
The long comparison uses that implementation. The
difference concerns recalculation of the drive. The
Collider reproduces the eight original archives byte
for byte.

## The electric test without the polarization drive

Recover the coefficient \(g\) in the mean relation
\(P'=P+J-g B\). This time \(J\) is the recorded transfer
and \(B\) is the actual magnetic channel. Give each
underlying magnetic mean complete freedom. The input
here is the calibrated instrument with independent Gaussian
meter errors, conditional on the transfer controls. The
calculation uses no predicted magnetic mean.

Each closing observation has variance 3 and each loop
observation variance \(3\alpha\) after projection. Use the
known zero initial momentum at preparation. For a window
starting after report 24, use its first measured opening
\(O\) instead. Subtract the closing sequence from \(O\)
plus cumulative transfers. Its mean is \(g L B\), where
\(L\) takes cumulative sums. Its noise covariance is
\(3I\) initially or \(3(I+\mathbf1\mathbf1^\top)\) with
the common opening error. Whiten both channels separately.
A singular value decomposition of the whitened integration
map gives independent unit-variance pairs \(X_j,Y_j\) with
\(\mathbb E Y_j=g s_j\mathbb E X_j\). Here \(s_j\)
includes the relative noise scale \(\sqrt\alpha\).

At the tested \(g\), the two combinations
\(R_j=Y_j-gs_jX_j\) and \(T_j=X_j+gs_jY_j\) are independent
by zero Gaussian covariance. The first is centred. Thus

\[
 \frac{\sum w_j R_j T_j}
 {\sqrt{\sum w_j^2(1+g^2s_j^2)T_j^2}}
\]

is standard normal conditional on all the \(T_j\).
Use \(w_j=s_j/(1+(g_*s_j)^2)^2\) with the finite
prediction \(g_*=hk\). These fixed weights only set
sensitivity. Squaring the test and clearing the denominator
gives a quartic inequality in \(g\). Keep every closed
bin on \([0,2]\) that can pass. On 4,096 equal bins the
code pays the absolute first derivative times the radius,
half the second derivative bound times radius squared and
a relative numerical margin. The derivative bound sums
the absolute polynomial terms at 2. Use simultaneous 99%
coverage for six sectors and three windows. The windows
overlap. The first and later groups include every available
report on their respective sides of the cut.

On all 3,674 active reports the reader separates the
lowest two gains. A zero coefficient fails in every
sector and window. Each column gives an outer interval
for a constant gain in the stated window.

| Degree and dimension | First 24 or stop | Later 2,557 reports | All |
|---|---:|---:|---:|
| 1, three | 0.140–0.247 | 0.143–0.219 | 0.153–0.209 |
| 2, five | 0.241–0.350 | 0.250–0.347 | 0.262–0.332 |
| 3, three | 0.319–0.489 | 0.318–0.464 | 0.333–0.440 |
| 3, four | 0.347–0.495 | 0.371–0.504 | 0.379–0.475 |
| 4, five | 0.431–0.608 | 0.426–0.572 | 0.443–0.554 |
| 4, four | 0.438–0.625 | 0.418–0.591 | 0.450–0.574 |

The native and finite gains survive each test. A change
between windows remains possible. One gain per sector
accounts for both within these errors.

### Can both windows use the same calibration?

Allow a common multiplier on the six-neighbour forecast
for the first three degrees. They have diagonal noise in
this reader. Multiply each \(s_j\) by the predicted
sector gain, use one as the reference multiplier and
repeat the test for multipliers from zero to two.
The same cutoff covers these three follow-up comparisons
at combined risk below 0.01.

The whole-history multiplier lies in 0.9409–1.0665.
The first window gives 0.9072–1.1084 and the later
window 0.9262–1.1001. The later value divided by the
first lies in 0.8356–1.2126. These compare groups
of reports with different coverage. Four preparations
end before the later window. Interpreting a multiplier
as an inverse length would require independent evidence
that duration per report, propagation speed and detector
gain stay fixed. No expansion rate follows from this test.

The [matched comparison](MATCHED.md) uses all 480 contacts
and equal counts within each history. It measures the two
responses even with a free transfer strength. On the same
blocks a ten percent increase in the hand angle relative
to the electric gain fails with the calibrated clock and
survives with a free second phase.

## Does the frequency need another constant?

As a follow-up take independent classical Gaussian errors
and the supplied drive. Vary the restoring gain \(k\)
on the entire principal sampling branch \(0\le hk\le2\).
Use \(B=k^2X/q+m\), \(P'=P+J-hqB\) and \(X'=X+hP'\).
In one description set \(q=k\), as in the band comparison,
using \(B=kX+m\) also at zero. In the other fix \(q\)
at the native spatial gain. This leaves the impulse
coupling unchanged when the frequency changes.

The [gain scan](profile.py) compares the joint likelihood
of the finite forecast to that of each candidate within
each sector. Reject a log ratio above \(\log 600\).
Under the tested candidate the expected ratio is one.
This covers six sectors at combined risk 0.01 within
each description. Convert each retained set to
\(\omega^2-\omega_{\rm finite}^2\) and intersect the
six sets to bound an additional common offset.

At report \(j\), the three predicted readings are
polynomials of degree at most \(2j\) in \(k\). Hence
the log ratio through 24 reports has degree at most 96.
On each interval parameterize the gain as an affine
function of cosine. Recover the coefficients on 128
cosine nodes. Bound the slope contribution on each
closed interval by the absolute centre derivative
times the angular radius. For cosine coefficients
\(a_j\), half the squared radius times
\(\sum j^2|a_j|\) bounds the remaining variation.
Bisect uncertain intervals up to depth 20 and keep
unresolved edges.

A single interpolation near the sampling limit missed
the direct fixed-coupling loss by 0.000235 at a loss
scale near two billion. Split at \(hk=1\). Use up to
24 reports in the lower half and the first six alone
in the upper half, comparing both predictions on the
same reports at every trial value. This follow-up
changes the sensitivity at high gains. The true gain
needs to pass its own window's test. Nineteen other
angles check interpolation against direct propagation.
The largest difference is below \(1.5\times10^{-7}\)
per mode. Use numerical padding \(10^{-5}\).
This is a floating point check.

With \(q=k\) the offset lies between −0.01800 and
0.01578. With fixed \(q\) it lies between −0.01103 and
0.00944. Both ranges include zero and the full two-band
intercept. A point comparison at that intercept over
degrees one through three gives log gains of 2.83 and
6.32 for zero added offset. This comparison informed
the [separate test](DESIGN.md#can-the-field-carry-an-additional-gap).

## Do the hands distinguish the same wait again?

Use the supplied triplet settings and the
[paired comparison](../registration/COUNTERFLOW.md)
with a free common phase at every appointment. The
doublet direction for the test comes from the earlier
[fit](../registration/paired_phase.json). Through
report 48 or settlement there are 7,181 pairs. For
5,163 immediate pairs the charged minus unit phase
lies between −0.418 and 0.442 radians on Spindle.
For the 1,505 with only a unit wait it lies between
−2.136 and −0.613. The intervals separate again at
the stated risk 0.001 across the four wait groups.
Loom admits zero in both groups. The reverse order
has only 79 pairs and admits every angle on both laws.
For the 434 pairs where both wait, the readings permit
equal turns. The [complete circular sets](report.json)
include the disconnected alternatives.

These signs test the order of local waits. They give
no conversion between the phase of a hand and the
duration of a period in the angular field.

## A separate test of the full added offset

The [test rule](extra.py) and the [bookings](DESIGN.md#can-the-field-carry-an-additional-gap)
were fixed at `29e7609e9`. Use 24 further Spindle starts,
up to 48 reports per sphere, and the 15 components of
the first three degrees. Compare zero added offset with
a common increase of 0.008233834459645373 in squared
frequency. Use the same drive and the two choices of
coupling above. No constant is estimated on these runs.

Across [48,015 readings](extra.json), whiten by the
classical meter errors. For each of the four forecasts
use its squared residual and its signed projection
toward its competitor. If the forecast holds, that
projection is standard normal. With squared losses
\(L_0,L_1\) and distance \(D\) between the two whitened
predictions, the score for forecast zero is
\((L_0-L_1+D^2)/(2D)\). Use the same formula with
roles reversed for forecast one. The cut is 0.00125
for each tail test, two-sided for the projection.

| Coupling | Separation | Z at zero | Z at full offset | Two-sided tail at full offset |
|---|---:|---:|---:|---:|
| Changes with the restoring gain | 3.18 | 0.64 | 2.53 | 0.0113 |
| Fixed at native value | 4.22 | 0.78 | 3.44 | 0.000584 |

All four upper chi-square tails exceed 0.14. The
directional test **excludes adding the full intercept
at fixed electric coupling**. With both gains changing
the same addition survives. Both versions with zero
addition survive. This comparison leaves smaller shifts
open. It gives no universal bound on particle masses.

## 2b · What would identify a free line?

The measured impulse constrains a gain. The frequency test
also needs the polarization. To see the ambiguity, hold
the electric coupling \(k\) fixed, with \(g=hk\). Write
the magnetic mean as \(B=\lambda X/k+m\) and update
\(X'=X+hP'\). The native choice is \(\lambda=k^2\).
Every replacement \(\lambda'\) gives the same mean after

\[
 m'=m+(\lambda-\lambda')X/k .
\]

Starting at the same \(X,P\), the equality of \(B\) gives
equal \(P'\), hence equal \(X'\), at every step. This
argument concerns means with unrestricted polarization.
The tests above freeze the source. A free oscillation needs
a preparation that constrains the drive independently.
Neither projection gives a stable, localized charged species
or a proper duration for its oscillation. The two deliveries
are a common record. No earlier cosmic epoch, redshift or
microwave peak follows from their order.

## Reproduce the comparisons

Use the [standalone Large Defect Collider](https://github.com/muellerberndt/large-defect-collider)
at `5e1371f8276a9b01989c3dbc855c178da660f31d` in a clean
checkout named by `STANDALONE`. The procedures generate
complete replays and verify both deliveries. From the
OPH repository root run

~~~sh
p=model.candidate_laws.unison_spindle.spectroscopy
python -B -m "$p.booking" temp/spectra "$STANDALONE"
python -B -m "$p.report" temp/spectra "$STANDALONE"
python -B -m "$p.extra" temp/gap "$STANDALONE" --generate
python -B -m "$p.extra" temp/gap "$STANDALONE"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/spectroscopy
~~~

Compare parsed values allowing numerical roundoff.
The input digests below are SHA-256. The seeds in each
series advance by 1,000.

| L2 inputs | Digest |
|---|---|
| [Eight original checks](../clock_replica/manifest.json) | `e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c` |
| Spindle manifest, 522093–569093 | `c010d2674f6ba4bf9f92cc427a9c2be93125f2d3d1586a8f2e4b12e488380b15` |
| Loom manifest, 522093–569093 | `1a5b9daa80120c05de7e538c3599b31873b403b1a10c4a782872980209e6ff6a` |
| Spindle manifest, 570093–593093 | `31236d048d46dea8b1bb5e2db0fd033b8f67aafb594f382e3b80236aada5f5e3` |
| [Angular tables](../../unison_loom/facets.json) | `b33911441a2f460ff9ccb4a896f37a2bc3fc65ab118790fe17bdc36970d32887` |
| [Clock calibration](../registration/paired_phase.json) | `1731402ad9ca6cf83a31e26f434ac97691467af24638168578923e05cde4b1db` |
