# A surveyed contour for the five-holder exterior

**2b · Area and exterior answers.** At prescribed proper volume \(V=4\pi(31/32)^3/3\), an area of at least 11.5 preserves all twenty exterior answers in the detector below. This is a sufficient contour for the [area threshold](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) in Proposition N.190. It uses a geometric calibration that can fail. It does not identify an entropy density per proper area.

**2a · Actual comparisons.** The [earlier intervention](lap_record.json) reads 152's trit at release or after one sweep. Keep every answer. At the same fifth sweep, read the terminal labels of every other guide holder outside the ball. Two prior local histories predict all 80 joint probabilities with a minimum above .000025 after numerical allowances. Only the guide is monitored. Other holders of the 317-site component need not be absent from the region.

[Receipt](rim_radar.json) · [Reader](rim_radar.py) · [Independent checks](test_rim_radar.py) · [Finite inequalities](RimRadar.lean)

## What fixes the shell?

Release **20261203-electric-seams-v1**, Level 2, seed 2026120113. The mounted manifest SHA-256 is
**1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594**.
The registered guide runs 152, 288, 291, 290, 153. These are consequences of the existing simulated [trit surveys](turn_records.json), [endpoint records](end_records.json) and [appointment calibration](tap_join.json) on those contacts.

Use proper radial distance from 152 and, as a geometric hypothesis, nonincreasing \(A(s)/s^2\) to the shell, where A is the proper area of the geodesic sphere. This includes the flat and positive-curvature round cases up to a hemisphere. Then

\[
 3V=3\int_0^r A(s)\,ds \ge r A(r).
\]

Thus any such shell with area at least 11.5 has radius below .993453. The nearest other guide seat, 288, lies one unit from 152 according to both trit inversions. All four other seats are exterior. This implication uses no entropy estimator, and does not require a constant curvature fit. The target volume is chosen in advance of comparing words to put the test near the first guide seat. It is a declared survey volume.

### Conditional transverse calibration

Supply an identification of the independently measured radial arms, angles and held pair lengths with those of a common proper spatial survey. For a constant curvature \(K\ge0\), including a static de Sitter slice, put \(k=\sqrt K\). The two direct tests between 291 and 153 give squared-distance intervals [1.62761,1.82170] and [1.61706,1.81115], rounded outward. The [trit inference](turn_survey.py) uses the discrete directional alphabet and the simultaneous 99% protocol. For radial legs \(l,m\) and cosine \(z\), use

\[
 \cos(kd)=\cos(kl)\cos(km)+z\sin(kl)\sin(km).
\]

At zero the squared distance is 1.723607. At \(K=.1\) it is 1.604865. Increasing K decreases the angular coefficient of the polar metric, so the comparison within a hemisphere rules out all \(K\ge.1\). The explicit volume \(V=\pi(2kr-\sin(2kr))/k^3\) and area \(A=4\pi\sin^2(kr)/k^2\) give radii .96875 to .97492 and areas 11.5700 to 11.7933. At fixed volume \(x=kr\) increases with K. If \(I=\int_0^x\sin^2t\,dt\), the derivative of \(\sin^2 x/I^{2/3}\) has the sign of \(3I\cos x-\sin^3x\), which decreases from zero. At \(K=.5\) the same volume would put 288 inside, reduce the number of words from 20 to 13 and predict 1.170605 on the held comparison.

The proper-distance identification is open. The trit instrument itself estimates squared vector displacement in the material convention, which favours the flat result. A genuinely independent transverse proper ruler and a volume match would be needed for an empirical spatial curvature claim. No causal count is interpreted as elapsed time.

## What fixes the word count?

The [two calibrated histories](end_history.py) and the independent clock comparison identify the one-sweep marks 16 at 152 and 26 at 153. The fifth sweep is a stipulated terminal appointment in that protocol. On the earlier-monitor arm the launch colour is certain. Use the four-sweep continuation W from those marks. For each terminal tag-pair projector F the desired readings are the rates of \(W^\dagger F W\) and, in the other arm, of \(P_i W^\dagger F W P_i\) for the three 152 trit projections. The trit is written once. Exterior labels commute at the terminal stop.

The endpoint inverses use the earlier calibrated turn matrices. With coefficient row w and analysis matrix B, propagate the input rate bound by \(10^{-10}\|w\|_1\), add twice the absolute residual sum of the predicted effect against wB and a numerical allowance of \(10^{-10}\). The largest allowance is below \(6.17\,10^{-8}\). This is a floating calculation conditional on the earlier calibrations. The tests independently propagate the branches by the registered generator. The forecasts reproduce both earlier 153 terminal marginals.

With only 152 hidden, the four terminal labels identify each placement of two distinct tags by exclusion. Every occurring interior answer therefore has twenty extensions, even though their probabilities change. With two seats hidden the three exterior seats give six ordered placements of both, six with just one visible and one with neither. The falls in area and count in the curvature control are conditional changes of the detector's accessible set.

For this register \(Q=\log20\) across the observed comparison. The bound with all trits included is \(\log60\) and the deterministic early arm leaves \(\log3\) unused. This exceeds the observed .88145-nat interior gain. Even the changed contour would remove only .43079 nats or less. The one-sided calibration therefore supplies b = 0 above the threshold, with no forced area loss on this register. Different interior questions or longer exterior histories require a new support test.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.rim_radar" | cmp - "$d/rim_radar.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_rim_radar.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/RimRadar.lean")
~~~
