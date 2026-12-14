# Can four local clocks rule out direct flat travel?

**Yes, for a specific reading of the first echo.** The four sides of a loop all return in two counts. Both diagonals return in four. No placement in flat space of any dimension gives those bins for direct round trips timed continuously until final reception. This survives arbitrary clock rates for prompt mirrors. A second experiment also rules out fixed nonnegative delays at the stations. Waiting for the next local count before reflecting can reproduce all the timings on a flat square.

[A second test removes the reflector](direct_marks.md). The new timing comparison allows a different duration for every tick.

[Pulse experiment](four_clocks.py) · [All twelve directions and the three pairs of marks](four_clocks.json) · [Checks](test_four_clocks.py) · [Earlier six-station comparison](elevation.md)

## Add two stations and set the angle readings aside

On the Level 3 follow-up use the [same registered field step](triangle_echo.md#one-clock-three-readings), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Hold matter fixed. The earlier five-beacon trial used faces 47 and 7 as stations. Use two of its ring detectors as additional stations. In cyclic order take A = observer 104 at face 47, B = 368 at 39, C = 344 at 41 and D = 87 at 7. Each has access to its indicated face. The comparison treats each instrument as a point, a hypothesis that a finite face can violate.

On fresh copies launch ±.1 at one face, compare the signed flux back at the sender with a unit mirror enabled or disabled on another face, and keep every outcome. Repeat with the two roles exchanged. Each launch defines zero locally. One continuing field record gives one count. These are simulated interventions on the selected chart. The four stations were selected after examining the possible routes.

| Pair | First count both ways | Signed echo contrast |
|---|---:|---:|
| AB, BC, CD | 2 | 1/9 |
| DA | 2 | 4/9 |
| AC | 4 | (23/189)² |
| BD | 4 | (4/27)² |

The threshold is .00001. Absolute errors up to .0000001 per raw mean contribute at most .000002 per contrast. The full field replay agrees with independently summing one- and two-contact coefficients and squaring for the first return. The threshold resolves these responses. It does not calibrate the first detectable signal as a light ray.

## Why no extra spatial direction repairs this test

Assume reciprocal straight travel at a common speed and static stations. Write dᵢⱼ for the continuous round-trip flight, a common multiple of Euclidean distance. The four times obey Ptolemy's inequality

    d_AC d_BD ≤ d_AB d_CD + d_AD d_BC.

For a short proof, put A at zero and send each other vector x to x/|x|². Distances between the new points are the old distances divided by the product of their distances to A. Apply the triangle inequality from B to D via C and clear denominators. Coincident points follow by continuity.

First assume prompt mirrors and a launch at a local count boundary. A count n at sender i means a duration in ((n−1)τᵢ,nτᵢ], with one unknown positive constant τᵢ per station. From either endpoint each diagonal exceeds 3τᵢ and either incident side is at most 2τᵢ. Thus each product on the right is less than 4/9 of the left, a contradiction. A fixed nonnegative delay local to the sender, the same for every destination, only tightens this ratio after subtraction. No conversion between clocks or measurement of elevation enters this argument.

## Allow a separate delay at each reflector

On independent copies B, C and D each send two signed marks 128 local intervals apart to A with no mirror. Average over independent signs, keeping the residual field from the first mark. A sees the tags at (1,129), (2,130) and (1,129) respectively. Under stable direct travel the physical intervals at the two ends agree in the static time coordinate. Even allowing each mark to fall anywhere in its count bin, each rate in A units lies in [1/r,r] with r = 129/127. Only comparisons of intervals enter. This uses the same stable conversion for each station in both experiments.

Now permit a directed time dᵢⱼ + uᵢ + vⱼ with an unknown nonnegative launch and detection delay uᵢ and unknown nonnegative turn delay vⱼ. Average the two directions. The resulting symmetric time is dᵢⱼ + wᵢ + wⱼ with wᵢ=(uᵢ+vᵢ)/2. This still obeys Ptolemy. To see this, add one station's w to its three distances. The right side minus the left increases by w times the sum of two sides of the opposite triangle minus its third side. This is nonnegative and triangle inequalities persist at each addition.

Even allowing each averaged duration an additional error ε in A units, the necessary inequality is

    (3/r−ε)² ≤ 2(2r+ε)².

It fails through ε=.03335. This excludes fixed endpoint delays under the stated timing interpretation. It does not exclude a turn delay depending on when a pulse arrives.

## Two ways to reproduce all the timing bins

* **Flat with a sampled reflection.** Place the stations on a square of side .9 in light units, with identical aligned clocks for this example. A one-way flight takes .9 or .9√2. Reflect at the next whole count. Final reception rounds up to 2 or 4. Immediate reflection would give 2 or 3. The turn delay depends on the incoming path even at the same reflector.
* **Curved with immediate reflection.** On a round optical surface of radius .6 use equally spaced longitudes at common unit-vector height .12. One-way lengths are .6 acos(.12²) and .6 acos(2·.12²−1). The continuous round trips are 1.868 and 3.481. Final reception again gives 2 and 4.

In both controls the one-way bins are 1 and 2 and the marked intervals are unchanged. They compare timings alone. Neither geometry was extracted from the source or predicts the full waveforms. The registered apparatus updates discretely. Calling the first nonzero response a continuously timed round trip adds a real premise. These records test that premise without establishing gravitational curvature. A decisive next comparison would need a calibrated bound on the phase of reflection relative to arrival, or a different clock and range theorem on these very records.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.four_clocks"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_four_clocks"
~~~
