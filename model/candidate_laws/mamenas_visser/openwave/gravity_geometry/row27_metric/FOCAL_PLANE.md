# Two exterior receivers and an intrinsic screen ruler

Both native triplets recover the same intrinsic ruler on the registered icosahedral screen. The localized launch on the four-port entropy source also changes the angular centroid of two exterior material detectors. **Exchanging the polarizers at fixed addresses reverses that shift. Summing a complete set of polarizations removes it exactly.** The controlled signal is a change in arriving polarization. [Prospective design and timing of supplementary controls](FOCAL_DESIGN.md) · [OpenWave's local metric criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#simplest-test-per-criterion)

## How two kinds of material recover the screen ruler

Observers address both orientations of all 30 seams, at the same active setting, on independent copies. For each of the two native triplets they prepare positive helicity along x, y or z and read each signed spin component. The nine means recover the material rotation matrix. The measured rotation angle lies on its short, nonzero logarithm branch. Adding the logarithm vectors for forward and reverse service cancels the commutator term. Dividing by the registered gain $-\pi\sqrt{2}/10$ gives the sum of the two endpoint coordinate vectors. Subtracting the sums on (8,9) and (1,9) gives the chord from 1 to 8. Angular and length ratios cancel the gain. [Tomography program](ruler.py) · [All signed-spin counts](ruler.json)

Each of the 30 squared edge lengths also reduces exactly to the integer 4 using $x^2=x+1$. This holds at both golden roots and hence in both triplets. Gluing the 20 Euclidean equilateral triangles along their equal measured edges gives a common intrinsic piecewise-flat surface of area $20\sqrt{3}$ in squared generator-coordinate units. Each vertex meets five faces and has angular deficit $\pi/3$. Their sum is $4\pi$. This construction uses the known face incidence. The ambient chord from 0 to the nonadjacent port 8 measures 3.23607 and 1.23607 in the two triplets. Extending ambient straight-line distance to arbitrary pairs would make the rulers disagree. [Exact quadratic-integer check](ruler.py) · [Finite chord and deficit algebra](CausalReadout.lean)

| Simultaneous 99% simulation bounds | First triplet | Second triplet |
| --- | ---: | ---: |
| Envelope of measured lengths on every face | [1.99911, 2.00089] | [1.99837, 2.00162] |
| Receiver angle at 1, between 8 and 9, radians | [1.04571, 1.04867] | [1.04449, 1.04989] |
| Sum of the 12 deficits, radians | [12.4893, 12.6436] | [12.4193, 12.7141] |
| Nonedge 0–8 in the ambient triplet coordinates | [3.23529, 3.23684] | [1.23458, 1.23756] |

The fixed-setting ruler is source independent by construction. Its area therefore cannot compensate a source-dependent entropy change in these units. The surface supplies a two-dimensional reference geometry. Establishing its proper area and its relation to elapsed signal time in the observer's spacetime requires a dynamical calibration. [Microscopic entropy source](../spatial_stationarity/README.md) · [Finite gravity premises G1–G6](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L118)

## What the angular signal measures

After the unchanged four entropy contacts, port 1 encounters external stations 8 and 9. Each prepares a pointer along one of the two calibrated chords and reads whether its own delivered polarization changed. Independent active-setting runs calibrate its read efficiency $g_i(d)$. A single exposure to incident polarization $\rho$ gives a local change probability $g_i(d)(1-d^\top\rho d)/2$. Dividing by the measured gain recovers the SWAP incidence. Some arms expose one station per trial. The joint arms admit the same launch at both stations, in each order, and retain zero, single and double outcomes. Every source strength has a localized launch at port 0 and its own matched blank. [Simulator](focal.py) · [Every source, control, order and raw count](focal.json)

Let $L,R$ be the two nonnegative gain-corrected incidences. Their angular centroid on a face of opening angle $\theta$ has tangent $(R-L)\tan(\theta/2)/(R+L)$. Subtract the blank centroid from the launched centroid at each source strength. The table compares this launch signal at $t=+1/32$ and $-1/32$. [Independent 60-decimal bounds](intervals.json)

| First-triplet detectors | Predicted change, microradians | Held simultaneous 99% interval, microradians |
| --- | ---: | ---: |
| Separate exposures | +62.7601 | [+51.3477, +73.4843] |
| Separate exposures, polarizers exchanged | −62.7601 | [−78.3886, −46.4349] |
| Both on one launch, order balanced | +59.3749 | [+47.6241, +70.0542] |
| Both on one launch, order balanced, polarizers exchanged | −37.9876 | [−54.5412, −22.0521] |

The reversal has a direct check. On separate exposures the same polarizer at either address gives exactly the same incidence at every source strength. The held intervals all enclose zero address difference. In a joint encounter the first detector can rotate the incident material before the second sees it. Both sites can change in one run. At the lower source strength with the launch on, the double-change probability is 0.0374913 with port 8 first and 0.0332436 with port 9 first. [Address crossover and joint receipts](focal.json)

The polarization-complete detector chooses x, y or z independently and uniformly at each site. For every normalized incoming first-triplet polarization, the three polarization probabilities sum to one. The mean SWAP activation is consequently exactly $1/3$, including conditional on all prior history. For either encounter order, the joint probabilities for neither, 8 only, 9 only and both are $(4,2,2,1)/9$ on every source and launch arm. The polarization sum gives zero angular redistribution. The held 99% angular interval with 8 first was [−36.675, +36.247] microradians, resolving the distinction from the positive signed-polarizer experiment. Second-triplet detectors give a fair activation bit at both sites because their stock is orthogonal to the incident triplet. [Finite polarization-sum theorem](CausalReadout.lean) · [Held material and activation tables](focal.json)

OW-27 asks for light bending and gravitational time dilation or Shapiro delay. The crossover identifies the apparent bend in this detector. The optical premise still requires an identified propagating excitation with an angular arrival or a travel time governed by the same source-dependent metric as the clocks. The complete incidence sum tested here is insensitive to every normalized first-triplet input. [OW-27 and the spherical comparison](../../../../interval_echo/openwave/submission_preparation/row_27/README.md)

## Reproduction and uncertainty

Run from this directory. The first two commands check the simulation counts. The third independently bounds the centroid shifts. The last checks the finite algebra in Lean.

~~~sh
../../../../../../.venv/bin/python -B ruler.py
../../../../../../.venv/bin/python -B focal.py
../../../../../../.venv/bin/python -B certify.py
../../../../../../.venv/bin/python -B check_lean.py
~~~

Signed-spin tomography uses $2^{36}$ simulated draws per component. Directional trials use $2^{44}$ draws per arm, $2^{15}$ event-level checks per terminal configuration, and independent active-gain banks. The polarization-complete experiment has $2^{46}$ draws per source, launch and order, split randomly among the nine label pairs. The large totals use exact multinomial grouping. Hoeffding intervals allocate $0.01/8192$ elementary failure probability. Uncertainty propagates through the matrix logarithms, chord construction, gain divisions, matched subtractions and angular calibration. The exact edge lengths and the polarization sum also follow algebraically from the registered law.
