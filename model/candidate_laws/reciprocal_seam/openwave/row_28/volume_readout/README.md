# Proper volume from shared echo and clock records

**A central observer can reconstruct a four-volume without counting repair
records.** Observer 0 names two events on its own clock. The region consists
of events that can receive a prompt signal from the first event and send
one back by the second. A clock and area survey of that region is sufficient
on the stated effective geometry. This is an exact implication and a
reference-instrument test, not an acquired Reciprocal Seam volume.

The [matched small-sphere diamonds](small_sphere_diamonds/README.md) establish exact shared intervals on Levels 1–3 and reject raw event count as a constant-gain four-volume meter at the frozen vacuum rates. They also give an exact shell formula for the consultation counts and a scale-matched held volume prediction.

**The first Level 13 qualification is done.** The independently
sampled added hands date two paired marks and distinguish a deliberate
beacon wait. Reversing a transverse tour uncovers scheduling delays
that rule out the tested tags as stationary prompt light. We did not
extract a native volume. A quiet tag also does not establish the
reference stress needed for cosmology.
[Level 13 trial](LEVEL13_TRIAL.md) · [Observer-relative vacuum audit](VACUUM.md)

**The signed follow-up separates field receipt from relay service.**
Reversed launches and a held signed read pass. Neither the archived
chart nor its low-band rebooked control provides a qualified delay
ruler, and booking moving stocks on the fixed circuit does not make
a reflector. [Signed Level 13 follow-up and next test](level13_field_signal/README.md)

## What the observers would record

- **Central time and range.** Observer 0 dates a prompt radial return from
  each surveyed station. Half the round trip times the calibrated signal
  speed is the optical radius $u$. The direct return and the stated
  turnaround time must be distinguished from waiting for enrollment,
  repair, or a shutter.
- **Clock rate.** A stationary station and the central observer identify
  two marks and compare the proper intervals their own hands record.
  With stationary propagation the ratio on the same repeated flight
  gives $q(u)$, the local clock rate per unit central time. A change in
  phase duty or propagation delay needs a separate control.
- **Area.** Surveyors compare independently calibrated transverse angles
  and ranges to bound the proper area $A(u)$ of each optical shell. For
  example, calibrated angular echo secants and a local bearing give a
  proper areal radius via $T'(\theta)=2r\sin\psi$ in light-speed units.
  This has a positive spherical-dust control but no native shared ring
  or sight calibration yet. Number of responders is not area.
  [Angular and ranging control](../../row_27/optical_transfer/ANGULAR_RADAR.md)

Start with a regular-centre, static, round effective region with identified
reversible direct radial rays. Let $s$ be the central proper time expressed
as a length and let $U=cT/2$ for the two central tips separated by proper
time $T$. In the optical chart the radial part of the metric is
$q(u)^2(-ds^2+du^2)$. Its volume element after integrating angles is
$q(u)^2 A(u)\,ds\,du$. Two factors of the clock rate occur because one
converts time and one converts radial optical length to proper length.
The events at radius $u$ are in the diamond for $|s|\le U-u$, so

$$
V_4(T)=2\int_0^U (U-u)q(u)^2 A(u)\,du .
$$

On an entire annulus $[a,b]$, multiply independent lower and upper bounds
on $q^2 A$ by the positive weight $(U-a)^2-(U-b)^2$. Sum the bounds.
Pass the numerator's lower bound over the denominator's upper bound
and vice versa to get the volume-ratio interval. This needs coverage
and warranted between-station bounds, not just precise endpoint clocks.
It uses neither a counting density nor a global repair time. The formula
also accommodates time-varying round profiles if regular two-way radar
coordinates exist and both $q$ and $A$ are bounded over each radius–time cell.
[Finite weight, monotonicity and rescaling proofs](OpticalVolume.lean)

A finite set of exact shell readings alone is not enough. A positive
smooth conformal factor that is one on those shells and on observer 0,
and differs only inside an unsurveyed annulus, preserves the prompt radar
times and all booked shell readings. It multiplies $q^2 A$ by its fourth
power between stations. It changes the diamond volume unless the integral
of that change cancels. This control does not assume the rescaled geometry
is also a vacuum Einstein solution. It tests what can be inferred from
the records *before* the branch or a regularity bound is established.

## How well the readout discriminates

Analytic controls used 96 equal optical annuli on the shortest interval.
The reader integrates a bounded shell profile without assuming de Sitter.
For the controls below, $H T$ names the curvature and duration used to
generate the input profiles. It is not provided to the reader.

| Analytic control | Enclosure for $V(2T)/V(T)$ | Held $V(4T)/V(T)$ |
| --- | ---: | ---: |
| Flat | 15.5077–16.5079 | 249.419–262.755 |
| de Sitter, $HT=0.45$ | 14.0763–15.0092 | 162.180–171.305 |
| de Sitter, $HT=0.9$ | 11.0790–11.8692 | 73.815–78.488 |
| de Sitter, $HT=1.8$ | 6.3614–6.9260 | 22.405–24.282 |

The displayed intervals are rounded outwards. The executable uses exact
rational bounds and checks all four cases are disjoint, common unknown
rate and area gains cancel, and the same reader encloses a separate
non-de-Sitter reference volume. Inverting only the first ratio of the
$HT=0.9$ control gives $0.8<HT<1$. This forecasts a held ratio in
$[63.9927,91.1119]$, enclosing the entire held readout
$[73.815,78.488]$ and excluding the other three reference cases. The exact
de Sitter ratio is strictly decreasing in $HT$ on the regular-centre
branch. The table does not describe the precision of any native instrument.
[Executable bounds](optical_volume.py) · [Exact receipts](optical-volume.json) ·
[OPH monotonicity derivation](../../../cosmology/level13_observers/README.md) ·
[Causal-diamond reference geometry](https://arxiv.org/abs/0706.0603)

## How it would bypass a cosmological-size Level 202 experiment

1. **Qualify the reader.** Existing Level 202 receivers on the archived
   electric/flux release `20261203-electric-seams-v1` distinguish signed
   wave arrivals on separate local hands. Those clocks date the booked
   exposures. They do not yet establish a prompt reciprocal radial
   ruler, a proper rate on a surveyed station or a transverse area.
   Earlier raw first returns fail reciprocity and the equal-area-per-beacon
   comparison. A bigger run using that reader cannot supply this premise.
   Start with Level 13 observer 0 and enrolled neighbour 67108864, whose
   original terminal hand does not time a tagged flight. On fresh matched
   preparations compare a direct echo with a deliberate wait, independently
   time two matching marks at both ends, and hold out a transverse reading.
   [Latest narrow receiver experiment with run digests](../../row_27/optical_transfer/CLOCK.md) ·
   [Failed clock and beacon shortcuts](../waist_test/README.md) ·
   [Level 13 clock enrolment and limits](../THREE_LEVEL_FRONTIER.md)
2. **Test the screen identification independently.** On the specified
   vacuum branch, infer $H$ from the diamond ratio and compare
   $H\sqrt{A_{\rm screen}/(4\pi)}/c$ with one, using the named observers'
   separate area and proper-clock calibrations. This ratio needs a common
   length–time standard, not absolute Planck seconds. It tests the scale,
   so also prove the nominated screen and the shared causal horizon
   describe the same boundary. The midpoint address map does **not** make
   every address an equal-area pixel on a round horizon. Its middle child
   subtends 20.31% more solid angle than a corner with the same number of
   descendants, at every level. This rules out that shortcut, not an
   independently established proper mean or a genuine area-preserving map.
   [Exact angular obstruction](ANGULAR_PIXEL_CHECK.md)
3. **Prove transfer, then use Level 202's fixed capacity.** A sufficient
   volume-ratio transport theorem is
   $(q^2 A)_L(a_Lu)=b_L(q^2 A)_{13}(u)$ on the same readout domain, with
   $a_L=2^{L-13}$ in independently linked proper-clock units and any
   constant $b_L>0$. The integral scales by $a_L^2 b_L$, so both ratios
   transfer without knowing $b_L$. This is an implication, not a
   demonstrated native profile law. Alternatively, prove the same-horizon
   screen identification and vacuum branch level-uniformly. Then the
   capacity theorem gives $H_{202}$ and there is no need to measure a whole
   Level 202 diamond or its acceleration. On the expanding geodesic
   congruence the inferred vacuum acceleration is $\ddot a/a=H_{202}^2$.
   Growing the duration of the central diamond increases its volume
   even in flat spacetime. That alone is not evidence of recession.
   [Independent finite capacity route](../direct_horizon_code/README.md) ·
   [Fixed-capacity implication](../README.md)

If the static de Sitter branch is already independently established, a
smaller premise check is available. One noncentral shell with measured
$q$ and $A$ fixes $A_H=A/(1-q^2)$. A second shell gives a held lapse
prediction. The volume test is useful when comparing branch profiles or
checking that this single-shell attachment generalizes.
[Existing static-shell implication](../THREE_LEVEL_FRONTIER.md)

A useful less exact transfer would be a uniform one-step refinement bound.
If the independent area attachment
$\beta_L=A_{H,L}/(20\,4^L P_\star\ell_P^2)$ obeys
$|\beta_{L+1}-\beta_L|\le C2^{-pL}$ for every $L\ge13$ with $p>0$,
then summing the 189 bounds gives
$|\beta_{202}-\beta_{13}|\le C2^{-13p}(1-2^{-189p})/(1-2^{-p})$.
This would bound the error in the fixed-capacity prediction since
$H_L/H_L^{\rm cap}=1/\sqrt{\beta_L}$ on the stated branch. Agreement
at three smaller levels without a uniform bound does not give this result.

The clock-only timelike control offers a separate way to identify the
radius on an already established vacuum de Sitter branch. It does not
require native light or area, but it does require free transported proper
clocks with measured relative rapidity at a shared junction.
[Alternative proper-time comparison](TIMELIKE_CONTROL.md)

From the repository root:

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout
python3 -B -O -m "$p.optical_volume" --verify
python3 -B -m "$p.angular_pixels"
python3 -B -m "$p.timelike_control"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/volume_readout/OpticalVolume.lean)
```
