# How many complete returns separate the marks?

**2a · Local readings.** P and Q can each identify the gaps \(3,3,3\) of the [four proposed optical marks](rail_circle.md) from four terminal electric rates. The same comparison with five marks distinguishes every pattern of positive gaps spanning at most ten returns. A separate three-reading test at each stop allows both a background and a gain of either sign.

**2b · Agreement.** Each receiver uses its own sharp G replicas and its own launch as zero. Comparing decoded intervals requires the same pair of triggers. A complete return is the unit tested. Once the [G modular calibration](rail_clock.md) and its trigger transfer hold, three returns on that reference take between .27214 and .27751 modular units. The two records permit tests of equal spacing without postulating the optical dates. They leave open the physical optical current and how many colour sweeps or field writes occur in one G return.

[Calculation](rail_elapsed.py) · [Receipt](rail_elapsed.json) · [Checks](test_rail_elapsed.py) · [Algebra](RailElapsed.lean) · [Clock counts](rail_lags.json) · [Electric counts](rail_signals.json)

## What is measured

These are replays of two independent simulated follow-ups on `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The receipt binds the same eleven homes and both files. Supply the [GABCDEHJKLF release](rail_motion.md) with one positive charge at 1597177767, ten vacancies, zero internal flux, the fixed outward unit at G and the five registered matchings per return. The unmarked wait ends with a placement and calibrated electric readout. The signed bin at field write three is zero exactly at G for both P (1597177765–1597177786) and Q (1597177412–1597177456). The required answer is binary. No colour guide, spectrum, intervening readout or phase gate enters the inference.

Let \(p_n\) denote the yes probability on a fresh copy after \(n\) complete returns. The launch row of `rail_lags.json` calibrates \(p_0,\ldots,p_{1023}\). A distinct row at stop \(s\) supplies a second comparison of \(p_{s+k}\) after delay \(k\). Direct trials in `rail_signals.json` give separate readings of \(p_0,\ldots,p_{10}\). The replay reuses equal lags under stationarity and assigns the gains algebraically. It adds no physical gain changes, shots or simultaneous marks. Within each test the query and calibration use distinct trials. Layouts and tests reuse counts.

All frequencies have \(N=2^{27}\) trials. With \(e=.00027\), simultaneous coverage fails with probability at most
\[
 2(2\cdot11\cdot1024+22)\exp[-2N(e-10^{-9})^2]<.000144 .
\]
This includes numerical allowance and assumes the calibrated reader and release. Combining with the independent inference of the [G clock step](rail_clock.json) by union bound gives failure below .000619. No independence between analyses is needed.

## Restart at the earlier mark

On a new copy at every pair \(i<j\), launch at \(i\) and stop at \(j\). Allow a positive source factor \(A_i\) and a positive receiver factor \(B_j\). The calibrated frequencies and the direct query give distinct estimates of the same ratio
\[
 Y_{ij}=A_iB_jp_{t_j-t_i},\qquad
 R_{ijkl}=\frac{Y_{ik}Y_{jl}}{Y_{il}Y_{jk}}\quad(i<j<k<l).
\]
Compare logs, allowing \(-\log(1-e/\widehat p)\) for every term in both estimates. For each row of the table enumerate the increasing dates in 0 through 10 with the first at zero. A wrong layout is excluded by its largest discrepancy in units of the joint allowance.

| Ordered marks | Resolved layouts | Smallest exclusion at P | At Q |
|---|---|---:|---:|
| Four, target \(3,3,3\) | 1 among 120 | 2.57 | 2.49 |
| Four, \(A_i=B_i\), all pairings | All 120 up to reversal | 4.65 | 4.62 |
| Five | All 210 | 4.88 | 4.85 |
| Six, pair 23 withheld | All 252 | 13.50 | 13.52 |

The four-mark ratio \(p_6^2/(p_9p_3)\) is .679298 at P and .678717 at Q. The tests independently recover the unique gaps by integer-count interval arithmetic. For six marks, delete every training ratio containing pair 23. Predict \(Y_{23}=Y_{13}Y_{24}/(Y_{14}R_{1234})\) using the calibrated ratio at the recovered gaps. The disjoint answer from the stop-one cohort has absolute log residual below .0014 and uses less than .127 of the allowance on every layout.

Four ordered marks cannot handle all patterns even with equal source and receiver gains. Reversing the gaps changes the six log terms in lexicographic order by \((u,v,0,0,-v,-u)\). These are sums of the endpoint shifts \((a,b,-b,-a)\), with \(2a=u+v,\ 2b=u-v\). Five marks are minimal in this unknown-gain pair protocol. Independent arbitrary gains on each pair could hide every positive pattern.

## Local packets under an affine response

For one packet allow any common offset and nonzero gain of either sign. Each packet may use a new calibration. Normalize the rates by subtracting their minimum and dividing by the observed span \(w\). A true normalized coordinate \(t\) writes the true rate as \((1-t)m+tM\) between the true extrema. Perturbing the rate and the two extrema by at most \(e\) changes this coordinate by at most \(2e/w\). Negative gain reflects the coordinate. Search both polarities, allowing the sum of the maximum normalized errors on each side. Every query has one match. The alias for a private stop hashes only the three training readings.

| Packet | Training offsets | Possibilities | Held tap | Largest absolute miss |
|---|---|---:|---|---:|
| Private date | 0, 1, 4 | 11 | 2 | .000170 |
| Restarted interval | 0 through 5 | 1,024 | 6 | .000413 |
| Unknown start \(s\) and integer stride \(d\ne0\) | \(jd,\ 0\le j<12\) | 86,360 | \(12d\) | .000578 |

Two taps under an unknown affine response can give at most order or equality. The first test uses the direct frequencies at zero and the delayed rows at the other stops. The last two use direct counts through ten, then the stop-ten row for later dates. The six extra calibration dates beyond 1023 come from the stop-nine row. For the stride test require \(s,s+12d\in[0,1023]\). Negative stride means reversed presentation of separate trials.

For a held reading set \(t=(x_h-x_i)/(x_j-x_i)\) using calibration taps \(i,j\) at the training extrema and the calibration answer \(x_h\). Predict \((1-t)y_i+t y_j\). If the error radii are \(e_x,e_y\), the slope magnitude is at most \(B=(w_y+2e_y)/(w_x-2e_x)\). The residual is bounded by \((1+|1-t|+|t|)(e_y+B e_x)\). The tests include a negative gain, an additive offset, corrupted held readings and zero contrast. Replay gains rescale recorded errors with the rates. A different physical gain before detection needs its own measured error and contrast.

An arbitrary restart at the first mark measures the interval from that mark. A hidden restart inside an interval destroys sensitivity to the preceding wait. An independent offset at every tap or a reset before every tap also removes the comparison. Reordering packets cannot give a universal time, a single-run trajectory or a conversion to the separate prepared colour paths. The G amplitude fails the [optical chord test](rail_circle.md) even on the identified dates.

From the research repository run

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m "$m.rail_elapsed" | cmp - "$k/rail_elapsed.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$k/test_rail_elapsed.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailElapsed.lean")
~~~
