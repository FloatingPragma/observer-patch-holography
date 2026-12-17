# One further clock distinguishes curvature from an isolated mass

[Plan](CLOCK_PLAN.md) · [Preparation and clock](exterior.py) · [Counts](exterior.json) · [Independent checks](test_exterior.py) · [Lean proof](Exterior.lean) · [Mass test](README.md) · [Light comparison](../row_27/README.md)

**Result.** At a fixed fraction of AC admissions the further clock gives the continuation of the static de Sitter fit. On the proposed spherical vacuum identification, its exact ratio forces **zero excess Schwarzschild mass**. Positive vacuum curvature remains. Thus the simplest continuation of the fitted clock cannot, by itself, explain attraction toward a localized mass.

## 2a · What the two counts mean

Use the [Level 202 six-home reconstruction](../../research/holography/common/settled/sky/METRIC.md) of reciprocal seam fork 204, job `20261216-v5-r13952-02`, shot 0, seed 2026120202. Manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Keep $q=1/2$ in both experiments. The source and background are held fixed in this hypothesis. The [three volume-matched preparations](README.md) instead change $q$ and cannot serve as two stations around one fixed source.

Calibrate each polar preparation by a separate signed exchange on A,B,D. From the resulting signed frequency use the [same running clock](../../research/holography/common/settled/skytime/README.md) at A,C in two fresh simulated banks. On every admitted pair it writes when the first signs disagree or the running fair second tallies agree. The rule never receives a radius. Per admitted pair its limiting rate is $\sqrt{(1-r^2)/2}$. Since $q$ is unchanged the limiting ratio per primary is identical. No detector event has been identified as occurring at a physical exterior station.

| Word | Contrast | Admitted pairs | Missed primaries | Ticks |
|---|---:|---:|---:|---:|
| 01 | 3/4 | 1,048,576 | 2,100,042 | 490,167 |
| 0001011 | 7/8 | 1,048,576 | 2,098,749 | 359,661 |

The squared ratio $h$ is **0.538392**. The long-record prediction is $15/28=0.535714\ldots$. For $M$ pairs and limiting rate $a\ge1/4$, the [renewal bound](../../research/holography/common/settled/skytime/README.md) places the mean count between $Ma$ and $Ma+9/8$, and the variance below $3M/4+27/8$. Use Chebyshev with failure probability .005 per clock, then extremize the positive ratio. This gives a conservative simultaneous 99% interval [0.47678, 0.60728] for the limiting squared ratio in this repeated experiment. The unmarked exchange period stays four at both settings and gives unity. The intervals cover sampling, with the calibrated polar preparation held fixed.

## 2b · Eliminate the vacuum curvature

Use the units of [the attraction calculation](README.md), with radii in units $L$. Assume the first clock is at the rim $R=\sqrt q\,(3/4)$, the second at $s=\sqrt q\,(7/8)$ in a static vacuum exterior. Require a common time normalization and the interior angular calibration $F(R)=1-R^2/q=7/16$ at the junction. This requires no surface mass layer. Surface pressure is allowed. For this exterior the vacuum equations give
$$
 N^2=C F,\qquad F(s)=1-2\mu/s-ks^2,\qquad h=N^2(s)/N^2(R).
$$
Here $\mu=GM/(c^2L)$ and $k=\Lambda L^2/3$. The constant $C$ cancels. Eliminate $k$ using $F(R)$ to get the finite inference
$$
 (7/16)h-15/64=2\mu\left(s^2/R^3-1/s\right).
$$
The multiplier is positive. With the measured clock law the left side vanishes. This fixes $\mu=0$, $k=1/q$, including when the background had been left unknown. A completely smooth junction reaches the same conclusion sooner, since the exterior minus interior derivative of $F$ at $R$ is $6\mu/R^2$. No continuity of that derivative was needed in the two-station comparison.

The simulation gives an apparent $\mu=0.000616$ with the conservative interval $[-0.01357,0.01648]$. The zero-background match $k=0$ gives $\mu=0.149155$ and $h=58/49=1.183673\ldots$. Injecting this value of $h$ recovers the positive mass. At fixed rim reading, a positive mass requires a smaller vacuum term, which explains the direction of the clock contrast.

**Limits.** This excludes one attempt to continue the same radial calibration into an isolated-source exterior. The matching uses an independent spatial premise. An arbitrary clock normalization without a rim gradient cannot supply $F(R)$. The measured settings are both prepared on the same homes. The test does not show that one is physically outside the matter, that the clock is a proper one or that a vacuum exterior exists. No upper bound on an actual particle mass follows. To test the physical reading, change the localized source while keeping the calibration, identify both ranges independently and predict the held clock or ray on the same observer records.

[Exterior.comparison and Exterior.absence](Exterior.lean) formalize the finite elimination and zero-mass result for any two positive, distinct ordered radii, without a fit to the background. They take the spherical vacuum relations and the two clock and rim identifications as hypotheses. For a second way to see the distinction, the quantity $(1-F(s))/s^2=k+2\mu/s^3$ must agree at the two radii when the same de Sitter lapse continues. The constant curvature term cancels on subtraction. No reading of a single clock at one site can make this comparison.

Run from the RER root

~~~sh
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_26/Exterior.lean)
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.row_26.exterior
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/row_26
~~~
