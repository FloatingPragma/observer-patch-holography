# The optical step in the received field

**2a → 2b.** Homes 0 and 15 can estimate a step from pin and rate readings
alone. The calculation uses no rolling reference, hand signs, target angle,
radius or bearing. The conversion of this measured pin response into an
optical angle uses the assumed conformal coupling. A separate angular fit
checks that conversion on the supplied round chart.

[Delivered data](receive.py) · [Calculation](optical.py) · [Numbers and digests](optical.json) · [Tests](test_optical.py)

## One estimate per distinct field record

The reader checks both Rise inboxes, then compares the full repair log
and the shape, type and bytes of lo, hi, close and the four rate columns.
The 195 commits in **early, late and horizon** match one another and the
[Arc series](../unison/round_screen/records/series/) exactly. The 37 in
**rise and vacuum** also match one another. The full commitments differ
because the laboratory and private signs are part of those commitments.
Repeated releases on a common field tape supply one optical measurement.
The unlaunched quiet trial is outside this test.

| Field record | First impulse | Measured δ | 99.5% interval | Rate spacing | Pin spacing |
|---|---:|---:|---:|---:|---:|
| rise | 1 | .06147388 | .06146167–.06148610 | .06147879 | .06146922 |
| early | 97 | .06146217 | .06143471–.06148963 | .06147066 | .06147145 |

All steps are in angular units per local active commit. The chart convention
gives .06147153. The two intervals cover simultaneously with probability at
least 99% under the sampling assumptions below. Reuse across matched releases
requires no new draws and gives no additional precision.

### Pin difference

Write O, P, C for the opening pin, middle rate and closing pin vectors.
The [Arc strokes](../unison/round_screen/FIELD.md#the-two-instruments) give
O = m x + ε₁, P = p* + η and C = m(x + h p* + ζ) + ε₂. All impulses and
opening kicks enter p*. With c = mh, the measurable difference is

    C − O − cP = ε₂ − ε₁ + mζ − cη.

At h = s = 1/3 the four independent terms have component variances
3, 3, m²/6 and 3c²/2. Their sum has variance 6 + 3c². This uses independent
imprecision and recoil and calibrated relative gains. Rescaling both pin
columns changes the estimate in direct proportion.

Use 32 commits starting at the first registered drive. Project the first
onto its normalized drive vector. Thereafter use the previous reported
rate vector normalized to unit length, using corner 0 if it vanishes.
Each direction is fixed before that commit's meter noises. Hence each
projected error has the same conditional normal distribution given the
past. The errors are independent even with causal replies. Let X and Y
sum the respective projections of P and C−O. Then

    (Y − c X)/√[32(6 + 3c²)]  has law  N(0,1).

Invert this pivot directly, retaining the dependence between X and the
error. With z the central normal quantile, put t = 32z² and D = X²−3t.
For δ = 2c the estimate and endpoints are

    2Y/X,     2[XY ± √(t(6D+3Y²))]/D.

A nonpositive D reports an unbounded result. The interval procedure is
for fixed calibration and an available 32-commit window, conditional on the
allocation path. Launch is predictable and settlement depends on independent
split signs. No later trigger pattern or success of a waveform fit is
conditioned on. The confidence statement uses ideal continuous Gaussian
meters. The arithmetic replay uses recorded binary64 outcomes.

### Angular check and both Wick predictions

[Arc's projection](../unison/round_screen/READINGS.md#the-pulse-experiment)
uses the chart's areas and bearings around the launch corner. Fit half-step
cosines to the rates and integer-step sines to closing pins for degrees
0 through 4. The first 24 of 37 impulse ages on rise and 64 of 99 on early
set the amplitudes and frequencies. On the remaining 13 and 35 ages the
largest relative waveform errors are 1.20% and 0.96%. These are development
splits. The separate pin calibration on rise uses eight of those last ages.
No fitted frequency or amplitude uses the estimate of δ.

For the discrete rotation, 4 sin²(θ/2) = h²k. The low spherical eigenvalues
differ by 2δ² in those units for degrees 0 and 1 in the round approximation.
Thus the spacing columns above use √[2(sin²(θ₁/2) − sin²(θ₀/2))]. This
cancels a common squared pin frequency. These checks reuse the same pulse
and have finite mesh and detector errors.

Use E = θ/δ and the [two response normalizations](../unison/round_screen/READINGS.md).
Under the quiet Gaussian, isotropic continuation and positive frequency
hypotheses, infer the Wick square from rates and fourth power from closing
pins, then swap them. For each of the nine lines through degree four the
[adjacent-line identity](../unison/round_screen/LATITUDE.md#why-there-is-a-shift-of-one-line)
predicts fourth over square strength (n+1)(n+2)−ℓ(ℓ+1). With measured δ
the maximum relative discrepancy is 0.494% on rise and 0.422% on early.
The ratios scale as δ⁻² and δ⁴. Over the 99.5% intervals above the maxima
stay below 0.534% and 0.600%, holding all fits fixed. This propagates only
the width uncertainty. Raising the closing gain 12.5% after calibration
puts every forward ratio above 1.59 and every reverse ratio below 0.80.

At the nominal width the early record reproduces Arc's ratios and latitude
predictions. The two channels are model predictions from linear response.
The experiment measures neither a fourth-power interaction nor a detector
at reconstructed depth. The launch does not excite all angular directions.
There is no 96-commit quiet preparation on rise or vacuum.

## What transfers from the 96 quiet commits

For early, late and horizon, matching log and field arrays imply identical
drives, conditional filters and projections. The reader recomputes them on
early. At the **nominal** chart calibration the [path comparison](../unison/round_screen/FIELD.md)
bounds event probability error versus the continuum rotation by 0.00645
through degree one (1,152 readings), 0.06239 through two and 0.65910 through
four. The observed source log advantage through degree one is −0.0201 nats
against the wave and 255.69 against frozen evolution.

The trigger is armed in this prefix. To justify the fixed-drive comparison,
couple each process to its own replay with replies disabled until the first
alarm. Before any alarm the template sum vanishes. For each model propagate
all 642 modal means and unconditional covariances from the thermal input,
given the measured load transfers. Replace the selected band by the exact
wave shears in the comparison and retain the other modes. For the relay's
rate difference let z be the minimum over 96 commits of (threshold minus
absolute mean) divided by its standard deviation. The union bound
192 exp(−z²/2) is below 1.81 × 10⁻⁴⁶ on each side. Adding both bounds to
the fixed-drive total variation gives the rounded bounds above. No
independence between successive relay readings is needed.

At commit 96 the [conditional quiet calculation](../unison/round_screen/QUIET.md)
gives total occupation .0018584 over 25 modes. Replacing them by displaced
vacua of identical conditional means changes any subsequent event probability
by at most .03441 under the same finite instrument. This second comparison
keeps the finite dispersion. The later 99-commit check gives χ² = 30.873
on 50 axes, lower tail .01529. The 95% set for additional isotropic variance
is empty. The anomalously small statistic persists in all copies. Neither
the quiet bound nor the wave comparison proves equality of the strongly
driven raw distributions.

Run `python -m model.candidate_laws.unison_rise.optical` from the repository
root to print the replay. The tests compare the recalculated results with
the archived Arc outputs and exercise a gain change and a missing window.
