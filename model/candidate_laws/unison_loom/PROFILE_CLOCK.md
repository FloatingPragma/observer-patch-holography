# What the signal order implies about the clock

**1 · Preparation, 2a · instruments, 2b · shared times.** The
[settlements and measurements](PROFILES.md) have two distinct
uses here. A mask of five bits asks whether a distant outcome
depends on the opening. A mask of one bit gives a response curve
everywhere. The first experiment tests communication directly.
The second places a conditional bound on a proposed clock.

[Loop reports](profile_readings.json) · [Electric reports](profile_electric.json)
· [Conformal test](profile_clock.py) · [Results](profile_clock.json)
· [Proper test](profile_proper.py) · [Results](profile_proper.json) · [Lean](Profiles.lean)

## Measurements

In each complete L2 history home 0 and home 319 can replay the
same readings. Keep the [original mask convention](DELAY_READER.md)
for the five seams at each selected corner. Compute
\(u=2\Phi(|\mathrm{lo}-\mathrm{hi}|/\sqrt{12})-1\) at the
opening. Keep the sign of the difference, the bin of width
\(2^{-40}\) for \(u\bmod 1/2\), all other settings and the
transactions. The bits are \(\lfloor 2u\rfloor\). The signs
preserve the load history. Each later comparator cancels the
shared electric component. Under the independent Gaussian
preparation the bits remain fair on this disclosure.

**Reach.** For corner 0 hide all five bits on seams 0 to 4.
Use corners 57 to 61, each at angular separation 165.45 degrees,
and each incident seam once. For each word score the squared
errors at loop labels 39 to 44, closings 38 to 43 and opening
averages 39 to 44. Use the negative sum divided by six.
The conditional means are [two block traces](READER.md) and
the [central electric balance](BALANCE.md) evaluated at the
candidate settings. Only the measurements enter as outcomes.
The combined word score is the sum, with the same proposed bits.
No Gaussian approximation to the rank is necessary. Under
conditional independence of the scored reports from these bits,
the recorded assignments are uniform on \(32^4\) choices. The
complete ledger has the bits. Hiding them tests communication
through the selected reports. The [second calculation](profile_front.py)
repeats the prediction by a different implementation.

**Profiles.** Reveal four relative parities as in the [decision
test](DELAY_READER.md). Repeat one mask at a time across twelve
questions. The unit vector \(e\) points from the conditional mean
for bit zero to the mean for bit one. Use the first component when
the difference has norm at most \(10^{-6}\). With midpoint \(M\),
four measured loop components \(Y\) and actual bit b, record

\[
 x=(2b-1)e\cdot(Y-M)/\sqrt3.
\]

This is a calibrated comparison with the answer disclosed for
scoring. A prediction of x is a prediction of the strength of
evidence. The [raw control](profile_readings.py) omits M.
Under the measurement calibration the guide to the mean is the
signed projection of the chosen forecast minus M. The guide
uses settings and transfers. The observed x uses the measured
reports, with either sign possible. In particular the calibrated
axis incorporates propagation information. An angular response
of this instrument alone cannot locate a physical detector.

For each sixfold corner also project six [electric reports](profile_electric.py)
on their own difference direction, subtracting the cumulative
seam gains from data and both forecasts. The closing at t and
the paired opening average at \(t+1\) measure the same residual.
Use labels 1 to 43. Group by the angular separation of the
corner from the masked opening on the [supplied round chart](../../archived_laws/unison/round_screen/geometry.py).
Collect the 18 sixfold classes beyond the incident ring. The
[full loop table](profile_readings.json) includes all 23 angles.

**Noise.** Conditional on the settings and gains, each raw
component error divided by \(\sqrt3\) is independent standard
Gaussian under the meter law. Two uses of one component share
its entire error. For each label add all signed vector weights
of a component in each class and divide by the class count.
If W holds those rows, the covariance is \(WW^t\). Halve this
for the average of the paired electric meters. Their half
difference has the same covariance with zero signal.
Use separate blocks for independent histories, labels and
instruments. The [checks](test_profile_readings.py) rebuild
the angular sums and apply the weights directly to the raw
components. These uncertainties condition on the four preparations.
They do not estimate variation over fresh spheres.

## A response rising in conformal time

Take equal proper periods per active label and a common origin.
In the flat expanding slicing use the [OPH clock construction](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2009),
**prop:pair-history-clock**, as a hypothesis. In units of one
period put

\[
 \eta_g(t)=(1-e^{-gt})/g,\qquad \eta_0(t)=t.
\]

The comoving light interval is the integral of inverse scale
factor in proper time, as in [Hogg's comoving distance](https://ned.ipac.caltech.edu/level5/Hogg/Hogg4.html).
The separation used below is the light travel distance in those
units. A version label has no such interpretation without the
clock assumption. The [hand](MODULAR_CLOCK.md) fixes a modular
increment on a supplied reference. Equating it directly to the
optical current gives \(g=2\pi\theta/\log 3\simeq3.005\)
for \(\theta=0.525344\) from L1. The [angular fits](PROFILE_FITS.md)
do not use that value as a calibration.

Let the class means at A and B be \(F(\eta_g(t)-d_A)\) and
\(F(\eta_g(t)-d_B)\) with one nondecreasing response F for
that instrument and fixed delays. Its latency and shape are
arbitrary. When A at label t exceeds B at \(t+k\), necessarily
\(\eta_g(t+k)-\eta_g(t)<d_B-d_A\). A reversed comparison at
later labels u and \(u+l\) forces the opposite inequality.
This remains true for positive averages of differences, since
at least one pair gives each strict order. See
[delayed and intervals](Profiles.lean).

Take A at 43.65 degrees and B at 136.35 degrees. Subtract B at
22 to 26 from A at 7 to 11. Then subtract A at 13 to 16 from
B at 41 to 44. For the electric check remove the last pair.
The second subtraction changes sign by design.

| Mean contrast | Early | Later |
|---|---:|---:|
| Loop | 0.0927 ± 0.0290 | 0.1301 ± 0.0368 |
| Electric, same comparison | 0.0896 ± 0.0214 | 0.1168 ± 0.0333 |

The least early interval must be shorter than the greatest
later interval. Hence

\[
 e^{2g}(1-e^{-15g})/(1-e^{-28g})<1
\]

for positive g. At 0.1 the ratio exceeds one. It increases
for positive g since \(k/(e^{kg}-1)\) decreases with k.
This excludes the entire range from 0.1 upwards under the
stated response hypothesis. This argument does not assume
a position for either group or a time of first detection.

## A response rising in proper time

Use a different model \(F(t-\tau_i)\), with a common nondecreasing
curve constant before arrival. A static baseline at a group
that cannot hear the source never rises. Suppose fixed comoving
source and listener radii, with angular separation \(\theta_i\)
from the centre. Let \(x_i=\sin(\theta_i/2)\). In the spatially
flat chart a point launch has comoving travel distances

\[
 D_i=\sqrt{a+b x_i^2},\quad
 a=(R_s-R_d)^2,\quad b=4R_sR_d .
\]

Choose increasing angles A, B, C. If C can hear the source,
the comoving light budget H remaining at emission is at least
\(D_C\). Set \(r=(x_C-x_B)/(x_C-x_A)\). Convexity gives
\(D_B\le r D_A+(1-r)D_C\), hence

\[
 \exp[-g(\tau_B-\tau_A)]=\frac{H-D_B}{H-D_A}\ge r .
\]

This holds for both radii free. A round surface also obeys
the convexity inequality because its distance is proportional
to \(\arcsin x\). A projected difference proportional to
\(x^2\) obeys it as well. If A exceeds B even k labels later,
then \(\tau_B-\tau_A>k\), so \(g<-\log(r)/k\).
The [Lean proof](Profiles.lean) checks the delay order, convexity,
remaining budget and order under a falling ratio. The exponential
flight relation is a geometric input.

Use A at 26.57 degrees, B at 90 degrees and C at 165.45 degrees.
For loops use A at 7 to 16 against B at 17 to 26, and for the
electric pair A at 5 to 14 against B at 15 to 24. Compare C's
last six with its first six labels in each series.

| Instrument | A minus later B | Rise at C |
|---|---:|---:|
| Loop | 0.1116 ± 0.0234 | 0.4049 ± 0.0373 |
| Electric | 0.1455 ± 0.0169 | 0.3014 ± 0.0284 |

The geometric ceiling is **0.09843** rounded. A second electric
comparison with B at 75.45 degrees gives a ceiling of 0.06959,
with the A minus B difference 0.0853 ± 0.0184. The noise
control for that pair gives 0.96 standard deviations and the
rise control gives 0.71. The proper-time test assumes the same
point placement, flight law, sign of the response and stationary
baseline. The separate five-bit test supports reach. Its rank
does not fix those premises.

## Uncertainty and selection

At each of ten [trial rates](profile_clock.py) choose two classes
and contiguous blocks for sensitivity using the guide and noise
covariance alone. Maximize the smaller predicted standardized
contrast for the conformal comparison. For the proper comparison
use the best first contrast compatible with a geometric ceiling
below the trial rate. Fix C before that search. Only the guide
chooses the blocks. Some weak guide comparisons reverse on data.

For an excluded rate at least one of the two population contrasts
must be nonpositive. If both exceed z standard errors, the
probability is at most the single Gaussian upper tail at z.
No independence of the contrasts is required. Multiply by ten
for the scan within a meter and test. At 0.1, the conformal
bounds are 0.0071 for loops and 0.0023 for the same windows
transferred to electric, rounded up. Electric windows chosen on
their own give 0.075. At 0.2 those windows give 0.00056.
The proper bounds at 0.1 are below 0.000009 and 0.00000000000000005.
These are conditional tests on explored data, without correction
for every research choice across experiments.

With a nonnegative profile and relative A gain in
\([1-\epsilon,1+\epsilon]\), use A divided by the upper endpoint
for the early test and the lower for the later one. At ten
percent the loop conformal comparison at 0.1 weakens to
2.47 standard errors on the weaker side. At 0.2 it retains
3.72. The proper comparison at 0.1 retains 3.93 for loops
and 7.64 for electric. Arbitrary changing gains, motion, a
signal spread across a ring and a detector with its own varying
rise time require separate tests.
