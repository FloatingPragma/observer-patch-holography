# Does the whole low-price band retain the three tags?

**Yes.** For every combination of the [four lines below the independent stationary floor](steady_floor.md), the three positive pairs give even signs together with probability above **.598** at any count. Coherent inputs can reverse the neutral charge profile. Choosing a delay uniformly from **0 through 12 sweeps** restores the positive centre and negative intermediate shell for every input in this band.

[Readings and two reversals](low_four.json) · [Calculation](low_four.py) · [Direct operator checks](test_low_four.py)

## Which signals persist?

Use the same [signed ten occupied holders](steady_pair.md) from 1557806147 through 1557806862 on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the four-count clock with waits, zero exterior, all writes and parked faces. These are simulated preparations. On each fresh release take one terminal measurement. The receipt gives the four line readings in order of increasing stationary price at each clock offset, in units of 10⁻⁹. All probabilities are per release.

| Terminal question | Bound over all inputs in the four lines |
|---|---:|
| Ranks 12, 34, 56 all even | > .598 |
| Also require adjacent positions within each pair | > .107 |
| Two determinants on the positive ranks, any layout | < .0262 |
| Two determinants and a neutral dividing cut | < .0206 |
| Last two holders report [identical positive colours](steady_end.md) | > .081 |
| [N gate](../row_14/steady_charge.md) with three even pairs | > .0087 |
| P gate with three even pairs | > .0023 |
| Each specified minority position in either gate | > .0003 |

The endpoint rate still exceeds the .061 upper bound after a definite neutral split up to eleven counts before a stop just after matching A. It can fall below the broader .0835 bound for determinants in rank order. Averaging off-diagonal phases away gives endpoint probability above .116. The four-dimensional version of [private recovery](steady_pair.md#why-the-bounds-have-no-last-sweep) transmits a private four-level input with probability .107 through the adjacent-even flag, given the same coherent receiver and phase assumptions.

## Which charge conclusions survive averaging?

For the [charge protocol](../row_14/steady_charge.md), the centre is seat 4 and the second shell is seats 2 and 6 counted together. Score misses as zero for both charge and gate frequency. Divide their means to infer charge per pass in units of e. The P centre stays above .04 in the entire band. After [dephasing](steady_floor.md), the N centre exceeds .02 and the N second shell is below −.05. This follows from the four diagonal inequalities for the respective joint scores minus their thresholds times the pass probability.

Two exploratory controls distinguish dephasing from a fixed appointment. Use the numerical phase convention of the supplied four lines. At offset 3 the normalized input (0,1,1,−1) passes N with probability .060588 and gives central charge **−.0355** per pass. At offset 0 the input (1,0,1,1) normalized passes N with probability .086236 and gives second-shell charge **+.0573**. Removing the coherence at unchanged populations reverses each anomaly.

For these two signs there is a shorter comparison. Fix any start sweep and offset and choose one of the next n consecutive sweep indices uniformly, including the start. Keep every attempt. With sweep multipliers zᵢ multiply entry ij of each compressed observable by

    (1/n) Σₖ₌₀…ₙ₋₁ (conjugate(zᵢ) zⱼ)ᵏ.

At n = 13, every offset gives a positive lower eigenvalue for the central score minus .01 times the N gate and for the negative shell score minus .005 times that gate. Every n from 1 through 12 admits an offset and input with positive second-shell score. This minimum concerns these uniform consecutive windows. It does not imply full dephasing. The arbitrary start sweep is covered because its phases only rotate the input within the band.

The tests compress the actual detectors to the four columns directly. They allow 10⁻⁵ operator error on each unit score, twice that for the shell. The [spectral calibration](steady_floor.md) allows 2 × 10⁻⁶ per column, hence under 4.1 × 10⁻⁶ for the frame and under 9 × 10⁻⁶ for the compressed unit effect. With sweep multiplier errors below 10⁻⁹, powers through twelve add less than 3 × 10⁻⁸ in operator norm by telescoping. The same bounds apply to mixtures. These tests assume support on the four lines. A low mean price alone permits higher lines. Both charge gates fire on every preparation here, so the profile is conditional on the terminal answer and does not identify two persisting species.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_low_four"
~~~
