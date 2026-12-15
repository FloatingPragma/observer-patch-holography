# First returns at three deadlines on the signed pulse

**The calibrated first opportunities give zero response on every launch. One later opportunity passes the same blank and produces a positive response by colour scattering.** The latter is an instrument control for interpreting a shift as a tide.

[Probabilities](mark_returns.json) · [Calculation](mark_returns.py) · [Independent replay](test_mark_returns.py) · [Terminal comparison](mark_echo.md) · [Source](six_marks.md)

## One history per trial

Use the prepared E,D pair, width 1/80, N=960 sweeps per delay unit. Its independently weighed central energy in the sign calibration is 13.81219. From the central sweep 360 count continuing D writes including waits. Draw a direction uniformly in solid angle independent of the source. Select one of the two sides by azimuth and a distance d from 1 through H=4 by rounding H sin(θ/2) up. The probability for distance d is (2d−1)/H². These are supplied choices of respondents on a path. No comparison establishes a home at the requested angle.

D1545 sends at s and s+2, with s=0 to the left and 1 to the right. At each send randomly exchange either 1 or 2 with 3, independently and fairly. At the chosen relay d links away test for 3 at s+d and s+2+d, clearing a first hit to 1. Leave the second hit to return. Use the [matched protocol](../row_27/middle_guide.md) and keep a yes only if the relay recorded both hits and the sender detected a returning 3. All other attempts count as misses. These are two reports compared later. A local sighting at the sender alone does not establish a reply.

The sender tests from the first possible return, either every write, or only on deadlines. Stop on its **first** hit. Obtain nested bits from one record by elapsed 3,6,9 after the second send. Use independent trials to evaluate the polynomial

    D = (P₂−P₁)² − P₁P₃

in the three cumulative probabilities. The earlier terminal probabilities on fresh copies would not give these bits. The latest observation has a 24-home past. The replay propagates the blank and all columns with one 2 there. Marks outside give the blank response, and the E partner distinguishes the two sectors.

| Sender tests | Blank P₁,P₂,P₃ | Blank D | D slope at zero load |
|---|---|---:|---:|
| Deadlines | 1/1024, 19/16384, 725/524288 | −1.31689 × 10⁻⁶ | −2.00036 × 10⁻⁹ |
| Every write | 1/1024, 11/8192, 883/524288 | −1.51061 × 10⁻⁶ | −2.57934 × 10⁻⁹ |

The slope uses one guide pair of unit weight. A single channel j of the collective preparation gives wⱼ times this slope.

## What the blank excludes

The [two leading hits](fair_markers.md) cost 1/(4·4ᵈ). The only 3 then present must stay for one write and cross d links on successive writes for the first possible reply. Thus at elapsed 1+2d the all-attempt prompt probability is p_d=2⁻⁽³ᵈ⁺³⁾. The factors are scaled isometries on all other marks. This also follows by replay on the full local code.

For any H with enough guide length, P₁≥1/(64H²), while even keeping every later return gives

    P₃ ≤ Σ_{d≥1} (2d−1)/(4 H² 4ᵈ) = 5/(36H²).

So P₃/P₁ ≤ 80/9 < 9, for every input here. Uniform **path** distances give ≤16/3. A negative constant-curvature optical blank would require Pⱼ proportional to sinh²(jz) and hence P₃/P₁>9. The flat limit has ratio 9. No common rate or efficiency repairs the raw blank.

## Correcting the losses and the timer

Keep only prompt returns and weight successes by 1/p_d on **all** launches. Remove three setup writes from first send, equivalently one from second. By corrected elapsed times 2,4,6 the means are exactly 1,4,9 divided by 16, with zero slope and D=0. Leaving the original timer at 3,6,9 after second send would instead give 1,4,16 divided by 16. These weights undo the known leading losses. A literal cumulative bit is available by thinning each accepted trial independently with probability p_H/p_d. Its rates have the common extra factor p_H=1/32768 and the polynomial and slope scale by its square. The count cost is real.

As a control keep testing every write and accept **all** later arrivals too. The same weighting and corrected times give 1/16, 1/4, 157/256 on blank. A leading loss correction alone no longer suffices.

The [three-rate inversion](sky_clock.md#route-1--one-station-three-probabilities) reveals a sign failure even after matching the hyperbolic blank.

**A later reply invisible to blank calibration.** Use the prompt rule with just one exception. At d=1 after a missed prompt also accept a first return at elapsed 5 after second send. On blank the outgoing 3 at the relay has stay and transfer amplitudes a=(1−i)/2 and c=(1+i)/2. After the missed earliest return the two adjacent amplitudes on the relay side are a² and ca. Their next contribution at the relay is a(a²+c²)=0. Colour 2 can carry information about the alternatives and spoil this cancellation.

The result is the same calibrated blank at every distance, but the three rate slopes are now 0, .0001383612, .0001383612. Thus D′=+.0000432379. Even an imposed **hyperbolic** reference passes this control. Set the cumulative distance lottery to sinh²(jz)/sinh²(4z) for j=1…4, z=2/75. With the same extra opportunity its calibrated blank has D=0 and the driven derivative is +.0000429805. Prompt alone gives zero. This change to the respondent booking is a synthetic control. The probabilities do not measure the angular distribution of the guide.

Both positive effects occur on fixed schedules. Compare the earliest prompt opportunity at every distance before identifying a change with direct light travel. A physically uniform responding rim, direct rays on a common geometry and the clock conversion remain open. The [collective bound](mark_echo.md#2b--a-sharp-restriction-on-an-early-return-survey) applies to one path pair. No nonzero limiting response of these bits is inferred.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_returns` in the repository root.
