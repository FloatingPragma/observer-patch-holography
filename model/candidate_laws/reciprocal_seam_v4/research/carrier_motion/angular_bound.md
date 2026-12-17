# Which dimension can observer 0 infer from the ten apertures?

**A single three-dimensional angular wave wins one comparison even when every candidate chooses its own speed. A pair of planar waves predicts that same comparison more accurately.** This is evidence for the proposed surface encoding. A signed displacement away from the surface requires another comparison.

[Proof N.265](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=501) · [Distant aperture teams and pulse readings](angular_pulses.json) · [Angle and speed calculation](angular_bound.py) · [Certified intervals and five more receivers](angular_bound.json) · [Independent tests](test_angular_bound.py) · [Upper bound N.143](seam_dimension.md)

## 2a · What the teams measure

Use Reciprocal Seam v4, release `20261203-electric-seams-v1`, Level 202 radius 13,952, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the wiring. In a simulated follow-up compare opposite test circulations with the charges parked. Use one free update per matched continuing local record including waits. Count from the launch. Repetitions, trigger matching, field integration including the initial value and the resolution of the signed measurements are supplied.

Observer 0 at 1597151118 participates in the first three aperture teams. Each team compares the oriented readings along a whole face. [The receipt](angular_pulses.json) names every owner and slot. We repeated the ten-face survey with a different recurrence on 100,366 merged faces, using the union of the neighbourhoods about all ten apertures. For the original ten, all 21,000 entries agree with the first acquisition within $5\times10^{-10}$. We checked the manifest and the local boundary relations. This replay does not hash the full material arrays.

For each frequency $p$, take the sine transform of the 210 cumulative readings with a Gaussian taper of width $\sigma$. Call the result $F_{ij}(p)$. Form

$$
 B_{ij}(p)=\sum_{0<q<p}F_{ij}(q)F_{ij}(p-q),\qquad
 V_{ij}=\frac{B_{ij}}{\sqrt{B_{ii}B_{jj}}}.
$$

Use .001 radians per matched write for the frequency grid. This product is computed from the driven response. For the interpretation as a correlation of two ordered legs, supply the stationary Gaussian vacuum and the calibrated primitive or measure the symmetric fluctuations independently. The archived histories contain no corresponding spontaneous fluctuation measurement.

## 2b · An upper bound that needs no speed

For identical translated scalar probes in a homogeneous isotropic space with positive definite covariance, every dimension at least four gives $V\ge-2/15$. The [finite inequalities](SeamDimension.lean) bound the four-dimensional angular average for every wave number and separation. Restriction to four directions gives the same bound in higher dimensions. This uses only the upper-bound part of N.143. The lower-bound flight data of that proposition apply to its regular limit.

| Taper | Links below −2/15 out of 45 | Links below −.218 |
|---|---:|---:|
| .025 | 12 | 0 |
| .032 | 12 | 0 |
| .040 | 0 | 0 |

The count includes a link if at least one of 161 frequencies from .160 through .320 crosses the threshold. The links and frequencies share data. These counts have no interpretation as independent trials. Matching the area and number of ports leaves the question whether two detectors act as identical translations.

## Let each angular wave choose any speed

Take team 2 at (1597151118, slot 2) and team 6 at (1597171793, slot 0), each with six links and unit area. At .025, the paired comparison at .252 lies between −.182484 and −.182482 in both directions, allowing $10^{-8}$ error in **every cumulative input**. We chose this pair and tolerance after inspecting the ten apertures.

Test one isotropic wave per frequency. Each dimension may choose its own travel parameter $T=L/c$ on the route, the same across frequencies. Give every model spectral weight $p$ and filter its odd extension at the final frequency. The test measures maximum absolute error across all 161 readings.

| Candidate | Error on the original six-link pair |
|---|---:|
| Line or plane, one angular wave | Above .050 for every $T$ |
| Three directions, one angular wave | Below .0446 at $T=17.84$ |
| Four or more directions, identical scalar probes | Above .04913 for every $T$ |
| Two independent planar waves filtered before pairing | Below .0216 at $T=18.66$ |

With the illustrative .045 tolerance every successful single-wave scale lies in 17.8298–17.8568 matched writes. That is a model-dependent delay parameter. The tolerance is a permitted error of the effective description, far larger than the rounding error. It makes no claim of exact agreement. The [reader](angular_bound.py) uses interval arithmetic for both directions, subdivision over all finite candidate delays up to a proved tail bound, and a complex strip bound on the angular quadrature. The two-leg scores use numerical quadrature. The threshold for four or more dimensions applies to the proposed effective reading, irrespective of the dimension of the hardware.

## What survives on new routes?

After the first test we fixed its frequency window, .045 tolerance and filter. Keep team 2. Use all five other unit-area six-link faces reached directly across the six edges of team 6. The remaining neighbour has area three and fourteen links. Each curve can fit a single delay separately on each path. These are new spatial comparisons with overlapping data and fitted delays.

| Remote team | Representative owner and slot | Spherical error at example delay | Can any spherical delay pass? | Planar pair error at example delay |
|---|---|---:|---|---:|
| 10 | 1597171793, 1 | .04776 | No | .02843 |
| 11 | 1597171792, 1 | .05459 | No | .03215 |
| 12 | 1597171796, 2 | .03953 | Yes | .01322 |
| 13 | 1597171797, 1 | .03742 | Yes | .01572 |
| 14 | 1597171921, 1 | .05015 | No | .03224 |

The interval check rejects every spherical delay on three routes. The separately filtered planar predictions all pass. One reason for this difference is that the order of the detector operations matters. At ideal resolution, the Laplace transform of $J_0(pT)$ is $(s^2+T^2)^{-1/2}$. Squaring the transform gives

$$
 \frac1p\int_0^pJ_0(qT)J_0((p-q)T)\,dq=\frac{\sin(pT)}{pT}.
$$

No normal position enters this calculation. Finite resolution changes the result if applied separately before the product. The single-wave interpretation can be useful even though the two-leg account predicts these readings more closely.

## Which comparison could establish a third position?

Place two distinguishable preparations at equal projected centre with different signed replies. Predict an independent change of range to a third team at a measured nonzero depth. Exchange the preparations and check the sign. [N.264](field_positions.md#can-a-single-mark-have-signed-depth-relative-to-the-colour-plane) supplies a signed displacement candidate on a different registration. The transfer to the same pulse, matter and clock preparation is open. A [surface-field continuation](RECONSTRUCTION.md#the-holographic-target) supplies an effective bulk under its limiting hypotheses. The ordering of the written records alone fixes neither the waveform nor the scale of the continuation.

## Reproduce

From the repository root, use the saved readings for the analysis. The first command also requires the registered archive and the adjacent Collider checkout.

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/angular_pulses.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.angular_bound
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_angular_bound.py
```
