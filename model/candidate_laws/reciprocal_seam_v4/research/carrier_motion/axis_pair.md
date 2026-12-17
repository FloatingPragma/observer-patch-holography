# Two moving tags select a relative side

**The first lower velocity and the last colour velocity have opposite normal components.** Relative to the plane of their three shared markers, the ratio is between −1.290 and −.403. This part uses signed displacement comparisons alone. The two receivers learn neither a port Gram matrix nor a dynamical inverse. If the nine distances within the two tracks are also calibrated, a single comparison bit resolves the remaining reflection and predicts a separate cross-time range.

[Receipt](axis_pair.json) · [Reader](axis_pair.py) · [Independent checks](test_axis_pair.py) · [Geometric identities](AxisPair.lean)

## 2a · Name the events

Use Level 2 of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256
\(\mathtt{1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594}\).
The archive fixes enrolment. The records below are existing simulated follow-ups with supplied preparations and settings.

The [monitored word](end_path.json) appeared 1,224 times on [262,144 trials](end_counts.json). At each matched appointment both labels were read. The colour and lower occupy different holders. On fresh copies the [exterior electric reading](tap_join.json) dates the appointments by the tail of the delivery pulse. That signal persists with the tags parked and serves only to date the marks. Each receiver counts its continuing writes from delivery including waits.

| 152 mark | 153 mark | Writes | Colour | Lower |
| ---: | ---: | ---: | --- | --- |
| 0 | 0 | 0 | A | E |
| 16 | 26 | 4 | B | A |
| 85 | 71 | 12 | C | B |
| 37 | 45 | 16 | D | C |

The letter key identifies A with 152, B with 288, C with 291, D with 290 and E with 153. These names identify revisits only. Reversing the order of the archived contact list and permuting its addresses leaves the signed answer invariant. Use [the material beat](BODIES.md#two-moving-tags-from-one-home-history) separately for the optional conversion of one write to 7.145–7.179 units of the selected two-mode modular clock. The finite velocities are interval averages of monitored positions. A skipped mark or an unobserved path belongs to a different experiment.

## 2b · A velocity ratio without lengths

Write \(u=B-A,\ v=C-B,\ w=D-C,\ z=E-D\). The colour steps are \(u,v,w\). The lower steps are \(-(u+v+w+z),u,v\). The [existing returns](turn_records.json) measure each displacement on three fixed pilots at each home. Take the signed two-end differences on the unique routes joining the marker reports. This uses contact enrolment and calibrated addition. It reads no elapsed time from path length. The component \(z\) enters the first lower route. Its independent **squared range** is reserved.

Call the projected rows \(X,Y,W,Z\), in that order. Form

\[
 P=\det(X,Y,W),\qquad Q=\det(X,Y,W+Z).
\]

They test both tracks, since adding \(X+Y\) to the third row leaves the determinant invariant. Both are nonzero, so any common linear description needs at least three independent directions. At dimension three the unknown common change of frame cancels in their ratio. For every nonzero linear functional \(\nu\) vanishing along \(ABC\),

\[
 \frac{\nu(v_{\rm lower,1})}{\nu(v_{\rm colour,3})}=-Q/P .
\]

The two durations are four writes each. The rank-three upper bound here uses the [material response](README.md#why-it-is-the-slow-band). If further directions are admitted, the ratio applies to the three measured coordinates.

| Home | Upper bound on P | Upper bound on Q | Q/P | Floors on final colour, first lower normal speeds |
| --- | ---: | ---: | --- | --- |
| 152 | −.02291 | −.00875 | [.3819, 1.3366] | .00527, .00201 |
| 153 | −.02749 | −.01108 | [.4031, 1.2899] | .00635, .00256 |

The speed floors additionally use unit-norm or weaker pilot functionals. Indeed \(|P|\le\|X\times Y\|_1 |h_D|\) for the signed height of D, and likewise for E. Divide by four for speed. No polarisation alphabet is used. Repeating a pilot makes the rank test fail.

**Counting uncertainty.** Each trit is −1, 0 or +1. Its variance is bounded by the pass rate, at most one half since the two equally likely filters are orthogonal. For each two-ended difference there are \(n=2^{20}\) independent trials per end. With \(L=\log(48/.005)\) and gain \(k=3/\sin^2(2\pi/5)\), Bernstein's inequality gives simultaneous error below \(k(\sqrt{L/(2n)}+2L/(3n))<.007\) for the 24 entries. Round out to 4430 signed counts at scale \(k/(2n)\). The [calculation](axis_pair.py) checks all 4096 corners per team with integer arithmetic. Each determinant is affine in each individual entry. The ratio therefore interpolates the corner ratios with positive weights proportional to the interpolation weights times \(-P\). The maximum cross-product one-norm also occurs at a corner by separate convexity.

## 2b · One more bit after length calibration

Take the [signed contrast trials](contrast.json) separately on the six pairs from each track. The shared triangle occurs twice, giving nine distinct lengths. These are rates under supplied maximizing filters. Their preparation uses the native port service. The reader takes half differences of measured pass contrasts conditioned on arrival, sums them and reads no predicted distances. The material interpretation and filter effectiveness are calibrations. An assumed absolute rate allowance of \(10^{-10}\) is propagated by interval arithmetic.

Set A at the origin, AB on the positive horizontal axis, C in the upper half of the first two axes and D at positive height. Subtraction of three squared-distance equations fixes both in-plane coordinates of either tip. One equation then fixes its height magnitude. Reflection of E preserves every input length, every simultaneous separation and both sets of speeds. Only the relative side remains. The following velocity components per write have errors below \(3\times10^{-7}\), allowing both input and display rounding.

| Interval | Colour | Lower |
| --- | --- | --- |
| 0–4 | (.25, 0, 0) | (−.1809017, −.3140576, −.0657164) |
| 4–12 | (.0904508, .0559017, 0) | (.125, 0, 0) |
| 12–16 | (0, .2022542, .0657164) | (.1809017, .1118034, 0) |

For a minimal alternative to all three lower projections, express the candidate first lower step in the basis of the three colour steps. Apply the same coefficients to the observed colour projections. On 152's second pilot, the same-side prediction is [.7086,.7368] and the reflected one [.3869,.5023]. The observed [.6949,.7510] exceeds the cut .6055. On 153's first pilot the analogous cut is −.5566 and the observed interval [−.4757,−.4196]. These are reductions of the same signed records selected after examining the contrasts. The simultaneous bounds cover all six pilots. One bit of the additional displacement suffices in this two-choice problem. With no such comparison the two solutions remain.

**Held prediction.** In this frame the selected placement gives \(\|v_{\rm lower,1}+v_{\rm lower,3}+v_{\rm colour,3}\|_\infty<3.6\,10^{-7}\) and \(DE^2=1\) within \(4.4\,10^{-8}\). Reflecting E reverses the first lower normal velocity and increases the square by \(4|h_Dh_E|\) to more than 1.27639. On separate trit range trials the two intervals are [.9266,1.0607] and [.9345,1.0686]. Hoeffding risk .005 for these two comparisons and .005 for the signs give 99% joint confidence conditional on the apparatus, monitored word and clocks. The separately reserved maximal contrast square is within \(10^{-9}\) of 1. These checks use fresh distance trials on a shared material convention. The link to optical or proper length remains open.

## Replay from RER

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.axis_pair" | cmp - "$k/axis_pair.json"
.venv/bin/python -B -W error -m pytest --import-mode=importlib -q -p no:cacheprovider "$k/test_axis_pair.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/AxisPair.lean")
~~~
