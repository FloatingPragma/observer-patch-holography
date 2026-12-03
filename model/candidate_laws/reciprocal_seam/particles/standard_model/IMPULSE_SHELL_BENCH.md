# Can a calibrated recoil pointer weigh the tagged stock?

An independently calibrated pointer reads the kick delivered at both launch and stop on the Level 13 guides. The clocked energy of the tagged weak stock does not follow one relativistic mass shell under that impulse assignment. Two fitted nonzero settings predict only **1 of 6** held outcomes on the 18-port guide and **2 of 6** on the 30-port guide. The same apparatus and fit recover **all 12** held outcomes on a supplied relativistic comparison. This rejects a specific momentum attachment. It does not weigh a native bulk excitation. [All counts and withheld predictions](impulse-shell-bench.json) · [Replay](impulse_shell_bench.py)

## Read the impulse from a second instrument

The new reference is a supplied free pointer on a line. It drifts for a fixed duration and reports which side of its calibrated origin it ends on. Its initial Gaussian packet is centred at rest. If its momentum changes by $J$, the drift reading has probability $P(Y>0)=\Phi(o+sJ)$. Calibrate $o$ and $s$ from independently known integrated forces $-1$ and $+1$, not from any tag energy or translation click. The seven held reference settings $0,\pm0.5,\pm1.8,\pm2.4$ all lie within the resulting intervals. These are simulated counts for a supplied mechanical standard, not a clock or ruler derived from v3 observer histories.

Apply the joint preparation pulse
\[
 U_k=\exp[ik(X-Y)] .
\]
Here $X$ is the position operator of the tag on an **assigned** unit-spaced guide coordinate. $Y$ is the reference pointer's coordinate. The preparation pulse shifts the pointer's momentum by $-k$. Even though this coupling specifies the ideal impulse, the shell fit takes its input from the recoil counts, not from the dial. The sign of the observed recoil reverses when we reverse the dial.

For the sharp-line comparison, keep the colour stock isolated on the parked aperture. The two alternatives of the retained weak tag have the same orbital generator and the comparison has no colour collision. Prepare the uniform one-stock guide mode and apply the pulse. After nine exposures of free guide evolution, book every possible stopping compensation on separate copies. The observer counts which compensation returns the tag to the zero guide mode. This is an operational stop in the guide, not a claim of rest in 3D. Exactly one compensation passes per incoming line. Its independent reference pointer records the opposite impulse to the launch pointer within their overlapping intervals. The recoil of this **output** compensation is the one used in the mass-shell test.

The optical or effective-bulk position of a particle is never read from an internal coordinate. $X$ fixes the coupling in this commissioned control. It does not establish that a unit change of the guide coordinate is a unit spatial displacement for a native observer, or that the same conjugate impulse is the physical momentum of the excitation.

## Weigh without using the recoil outcome to set the energy scale

On separate matched copies, compare the energy of the released tag and parked colour with the same colour without the tag. Both banks use phase against the idle apparatus. Book an initial exposure of $1/16$ and double it to resolve the windings without choosing a dispersion curve. Use both quadratures. The energy records are independent of the stopping comparisons. The measured line at zero impulse is 16 exchange units on both guides. The direct seam energy of the sharp line is also checked by an independent finite calculation.

Fit $E^2=G^2+c^2p^2$ on the two nonzero settings 2 and 4, using $p$ from the output recoil pointer and the measured energy relative to colour alone. Neither $G$ nor $c^2$ is fixed, and the zero setting and four other magnitudes plus one reversed sign are withheld. Each input interval is carried to the prediction. The interval method overbounds the feasible fit, so disjoint prediction and observation intervals exclude every fit with those training intervals.

| Test | 18-port guide | 30-port guide |
|---|---:|---:|
| Fitted zero-impulse energy without using the zero reading | 16.0295–16.0336 | 16.0030–16.0054 |
| Measured zero-impulse energy | 16.0000 | 16.0000 |
| Held outcomes covered, tag | 1 / 6 | 2 / 6 |
| Held outcomes covered, supplied relativistic control | 6 / 6 | 6 / 6 |
| Held outcomes covered when the measured zero directly anchors the tag fit | 0 / 6 | 1 / 6 |

For example, the outermost held setting on the 18-port guide predicts **17.755–17.785** but weighs **17.500**. A fit made only on the 18-port guide covers **0 of 8** 30-port tag outcomes without refitting, while the relativistic control transfers **8 of 8**. The observed band follows $17-\cos k$, as expected from the literal one-stock swap-and-contrast operator on the held circuit. The result is a finite rejection of the exact shell for this calibrated impulse dictionary. It does not reject a restricted small-momentum approximation, a different coupling that has independently justified physical momentum, or a different dressed branch.

## Recheck the original released packet without forcing a sharp momentum

Repeat the [earlier two-stock release and colour-only energy subtraction](MATCHED_TAG_OBSERVABLES.md) with the same packet envelope, centre, reference, flight clock and three contact menus. Vary only the weak stock's launch pulse. Record that impulse on the separate reference and compare the unfiltered terminal energy to the matched colour-only control on each menu. New terminal material-port and guide-mode banks are acquired separately. There is no zero-mode gate or localization selection in the energy bank.

For these original packets the launch recoil is measurable, but the released tag is not one selected outgoing momentum. On each tested menu and setting the largest terminal guide-mode bin accounts for at most **25.11%** of the starts. Thus substituting the launch impulse for the post-collision momentum of an unfiltered packet would combine measurements on different preparations. Do not fit that packet's mean energy to a single detected guide bin. The sharp-line rejection above avoids that error, but the sharp-line branch is a deliberately different preparation. The released packet still needs an observer-calibrated impulse transfer on the same detected excitation, including the recoil taken up by the open contacts.

No SI or electron-mass calibration enters the test. A receiver measuring actual inertial momentum, with a physical clock and a validated energy reference in the same observer records, would make the [finite mass-shell comparison](../../../../../Lean/Geometry/MassShellKinematics.lean) applicable to the emergent field.

Replay from the RER checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.impulse_shell_bench --verify
~~~
