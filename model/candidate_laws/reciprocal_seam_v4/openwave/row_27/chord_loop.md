# Two spokes and a crossing on one clock

**Observer 346 records each single return at count four. With two mirrors the first joint response arrives at six, six or five for the three nominal 60° pairs.** The same equal-radius optical model cannot give all three times at those exact angles. An extra 90° pair tests the effect of bearing uncertainty. With one further clock comparison the common spherical rim fails even at the stated angular precision.

[Experiment](chord_loop.py) · [Records](chord_loop.json) · [Ordered paths](test_chord_loop.py) · [Independent bearings](centre_beacons.md)

## 2a · What 346 records

Reuse the Level 3 field follow-up on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Hold matter fixed. Use the [same field step and unit mirrors](triangle_echo.md#one-clock-three-readings) with one continuing record per step. At count zero 346 launches ±.1 on face 127. After each step every enabled mirror adds its local flux to its potential. Nothing at a mirror specifies an arrival time.

For each setting let F be the plus-minus difference in mean returning flux at 127 divided by .2. On fresh terminal copies measure F for both mirrors enabled, each alone and neither. Keep every attempt. Subtract the neither result from each single result to measure the spokes. Form the joint contrast

    C = F_both − F_left − F_right + F_neither.

The detector angles use the earlier independent direct beacon records, with squared responses along the six spokes at 60° steps. The pairs were selected from that survey after inspecting the earlier timings. All counts below are now on 346's clock.

| Mirror faces | Observers | Nominal separation | First joint count | First C |
|---|---|---:|---:|---:|
| 115, 47 | 325, 104 | 60° | 6 | 2/19683 |
| 45, 40 | 105, 84 | 60° | 6 | 16/19683 |
| 47, 7 | 104, 87 | 60° | 5 | 4/2187 |
| 115, 40 | 325, 84 | 90° | 7 | 4/59049 |

Expand the linear updates into paths. Subtraction cancels terms missing either mirror. The first surviving paths visit each once, in either order. Each spoke takes two steps each way. If the shortest crossing takes d steps the first joint count is 4+d. The earliest one-way potential-to-flux coefficients are positive sums over shortest paths and agree on reversal. The leading C is twice their product over the three legs. The test independently disables all but the two earliest kicks for each order, recovering half the coefficient each way. With absolute errors at most 10⁻⁷ per raw flux mean, the joint contrast error is at most .000004. A threshold of .00001 resolves each onset. This is a requirement on repeated trials.

## 2b · Test a common optical rim

Assume stationary point instruments, equal radial optical distance a, the detector angles as central spatial separations, direct shortest null propagation and prompt redirection between legs. Assume launch on a count boundary and rounding only at final reception, with count n covering (n−1,n]. The common spoke duration s=2a lies in (3,4]. A loop time is s+c(θ) for a single crossing between the two stations. In any static spherical optical geometry c depends only on angular separation on one rim. The nominal 60° results already contradict that assignment.

**Allow angular errors.** In a flat optical geometry the loop duration is s[1+sin(θ/2)]. Allow .000073 radians per bearing as in the beacon test. Count five at 60° requires s < 3.34. Count seven at 90° requires s > 3.51. These requirements are incompatible. The error budget assumes the detector convention is physically calibrated.

Even with a general optical line element da²+w(a)²dΩ², for β ≥ α > 0 up to π the shortest crossings obey c(β) ≤ (β/α)c(α). Keep the radial profile and stretch the angular traversal of a shortest path by β/α. One can first replace its angular trace by the shorter great-circle arc without increasing length, by parametrizing that arc proportionally to the original angular travel. A path through the centre works at any angle. With exact 60° and 90° the last two records would require

    6 < s+c(90°) ≤ s + (3/2)(5−s) < 6.

With the same angular errors put k=(π/2+.000146)/(π/3−.000146). A surviving spherical interpretation would need 3 < s < 5−1/(k−1) < 3.0015. A tighter independent spoke timing could close that residual interval. The current spoke bin alone cannot.

### The existing two-pulse comparison closes this interval

Use one additional [station clock](centre_beacons.md) under the same static calibration. Observer 104 sent two beacons 64 local counts apart. Their responses at 346 are 64 counts apart. Allow the emission and reception events anywhere in the indicated bins. With unchanged propagation, a count at 104 lasts at most 65/63 central units. On the 47–7 comparison, 104 sees the round trip to 87 by local count two. Assuming prompt reciprocal propagation and launch on the count boundary, the one-way crossing therefore takes at most 65/63 central units.

If the endpoints share the proposed rim, stretching angular travel from that 60° crossing to the 90° one gives

    c(90°) ≤ k c(60°) ≤ k · 65/63 < 1.55.

Yet the count-seven loop on 346 requires c(90°)>6−s≥2. **No common optical rim satisfies the combined readings**, including the stated errors. There is no need for the clock zeros to coincide. Even allowing different radii, the total cost of moving the two 90° endpoints radially onto the two 60° radii must exceed .45 central units. Otherwise rotate the shorter comparison, stretch its angular traversal and join its ends to the other endpoints along radii. This bound applies to either pairing. Equal direct count bins can conceal different radii.

This is a response to both interventions. It does not identify an individual ray, a proper time per field count, equal radii or physical bearings. Discrete turn delays, extended apertures and multiple paths remain possible. This Level 3 survey supplies no [proper shell ruler](../row_26/angular_area.md) on the six-holder Level 4 source.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.chord_loop"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_chord_loop"
~~~
