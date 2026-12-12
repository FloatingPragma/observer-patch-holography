# What happens if the observers leave the doublet unresolved?

**The calibrated body can move inward at a later reading even with the same launch for both source signs.** On the enrolled Level 4 sphere, after one exchange action, five of the 80 guides give this result. On a regular continuation, the part proportional to inverse distance squared changes its radial sign between opposite bearings. The inward contribution common to the two bearings begins one order later.

[All settings and counts](unfiltered.json) · [Reproduction](unfiltered.py) · [Finite bearing identities](Unfiltered.lean) · [Probe, calibration and source](README.md)

## First test the released position

Prepare the same equal mixture of the two source-free excited modes on every copy. This preparation uses a spectrally isolated doublet. Resolving an individual member in the source field is unnecessary. Use the same displacement calibration for both polarities of the two-hub source. A second test starts in the ground sector. The ten-owner guide, the exterior conditions, the two electrodes and the convention \(b_{\rm el}=1/18\) are as in the [short-exposure test](README.md). All 840 placements enter the final position. Each dwell is a booking in local exchange action with the field step held.

| Launch at one exchange action | Mean over signs points inward | Both signs individually point inward |
|---|---:|---:|
| Ground | 50/80 | 0/80 |
| Equal mixture in the doublet | 44/80 | 5/80 |

The five homes are 52, 182, 220, 280 and 449. The first of these was chosen **after** the survey for a second calculation on all 5,040 labelled words. Observers report the mean position \(X\) of the four charged stocks and their dipole \(D\). The source-free calibration gives the fixed coordinate \(Z=X-0.0139480649D\) in both directions. Simulated position comparisons with a blank at home 52 give the following inward shifts in millionths of a face spacing.

| Position | Negative source near | Positive source near |
|---|---:|---:|
| \(X\) | +788.341 to +790.882 | −754.277 to −751.736 |
| \(Z\) | +7.490 to +10.031 | +34.206 to +36.746 |

Each observer comparison uses fresh copies. Given a reported coordinate \(z\) in \([-1,1]\), score a success with probability \((1+z)/2\). Twice its frequency minus one estimates the mean coordinate. A Hoeffding envelope over the six sign, blank and coordinate settings gives simultaneous coverage of at least 99% with \(2^{45}\) virtual trials per setting. It applies at the stated dwell and the fixed rounded calibration. It does not include preparation or calibration errors. The actual displacement changes with the choice of position. The sign-even response is zero at initial acceleration for either fixed launch. This later reading measures a nonlinear effect.

## Is an inverse-square term still possible?

Take a fixed finite probe, a fixed preparation and duration, and a fixed vector position meter in laboratory axes. Compare the two polarities of the same incident work \(W\) with a source-free blank. Let \(Y_t(W)\) be twice that displacement divided by dwell squared, and let \(Y_t^+(W)\) denote the average of \(Y_t(W)\) and \(Y_t(-W)\). This normalization is convenient for comparing pulses. It is an acceleration only in the zero-dwell limit.

The matrix exponential of the finite generator \(H_0+W\) is analytic in the work entries at fixed dwell. Thus the sign average loses the odd powers, and the blank removes the constant. Write \(B_t\) for the quadratic response, with \(Y_t^+(W)=B_t(W,W)+O(\|W\|^4)\). The [regular screen derivation](README.md#predicting-the-leading-term-before-the-long-range-calculation) gives
\[
 W=\frac{W_1(u)}{R}+\frac{W_2(u)}{R^2}+o(R^{-2}).
\]
Here \(u\) is the unit bearing toward the source. \(W_1\) is the uniform electric challenge, linear in \(u\). \(W_2\) is the harmonic quadratic challenge, unchanged when \(u\) reverses. Consequently
\[
 u\cdot Y_t^+
 =\frac{u\cdot B_t(W_1,W_1)}{R^2}
  +\frac{u\cdot[B_t(W_1,W_2)+B_t(W_2,W_1)]}{R^3}
  +o(R^{-3}).
\]
The first coefficient reverses on the opposite bearing because the projection reverses and both \(W_1\)'s change sign. The second keeps its sign. The [Lean check](Unfiltered.lean) proves these finite coefficient identities for an arbitrary response tensor and bounds the paired residual. The analytic expansion and the field identification above are separate steps.

Therefore the sign-even inverse-square term of this experiment cannot point inward on both opposite bearings. This uses **no** rotational symmetry of the detector. Holding a source-facing orientation, changing the exposure time with radius, or using a source-selected spectral member would change the hypotheses. The [resolved lower-line test](README.md) makes exactly such a selection.

## A prediction from the unforced apparatus

Compute the three coefficients \(v_0,v_1,v_2\) of the propagated amplitude in powers of \(s\) under \(H_0+sW\) by a single block exponential. The diagonal blocks are \(H_0\), the first subdiagonal blocks are \(W\), and the input occupies only the first block. The quadratic probability coefficient in each word is \(|v_1|^2+2\operatorname{Re}(\overline{v_0}v_2)\). Evaluating this for \(W_1\) and for \(W_1\pm W_2\) predicts the two vector coefficients above without using any displacement at finite \(R\). Direct propagation with the full lattice voltage and both polarities then tests them.

For the ground mode with six upper singles at dwell four, the guide's reflection symmetry removes the radial inverse-square term on the tested lattice axis. The transverse term survives. A separate uniform electric challenge with the same leading gradient reproduces that transverse signal.

| Radius | \(R^3Y^+_{\rm inward}\) | \(R^2Y^+_{\rm transverse}\) | Uniform control, scaled transverse |
|---:|---:|---:|---:|
| 4 | 0.00082315 | 0.00020123 | 0.00021626 |
| 8 | 0.00077135 | 0.00021097 | 0.00021479 |
| 32 | 0.00075701 | 0.00021409 | 0.00021433 |
| 64 | 0.00075630 | 0.00021425 | 0.00021431 |
| Prediction | 0.00075607 | 0.00021430 | 0.00021430 |

Taking the uniform challenge on the two opposite transverse bearings gives radial coefficients −0.00021430 and +0.00021430. At the equivalent strength for \(R=64\), the measured scaled values are −0.00021431 and +0.00021431. The same bearing test covers the mixed doublet and a changed medium with six vacancies. The readings depend on the mode, exposure and medium.

These are model experiments on the named finite guide and a regular two-dimensional continuation. They establish a source-sensitive position reading. The bearing reversal, the uniform-field control and the shift of the raw centre distinguish it from an isotropic inverse-square attraction of measured masses. A mass response through a different process remains an open question.

## Replay

The receipt records release 20261203-electric-seams-v1 and manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. In each regular record the direct columns are radius, scaled inward even component, scaled transverse even component, scaled uniform transverse component and \(R\) times the inward odd component. The opposite-bearing columns are predicted radial second and third coefficients and measured scaled uniform response.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.dipole.unfiltered --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_26/free_attraction/dipole/Unfiltered.lean)
~~~
