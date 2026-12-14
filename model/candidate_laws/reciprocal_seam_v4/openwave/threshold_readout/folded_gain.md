# Does the crossing strength turn at the cheapest charged line?

**Observers detect transfer on both sides of the measured beat. On this guide any monotone change in the squared transfer ratio relative to a booked crossing is below .00028 across that interval.** A change conditioned on the neighbour breaks the prediction. Its apparent trends in the two directions have opposite signs.

**2a · Observer measurements and effective quantum fields.** We test a frequency-dependent coefficient for a charge transfer between prepared lines. The clock measures folded angles per sweep. The comparison neither calibrates an isolated rest mass nor identifies transferred spatial momentum.

[Probabilities](folded_gain.json) · [Replay](folded_gain.py) · [Independent checks](test_folded_gain.py) · [OW-23](../row_23/README.md)

## The scale and the two orders

Use the [same signed ten](../row_15/nine_meter.md) from 1557806147 to 1557806862, Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups on archived wiring. Hold exchange 8, retain all electric prices, waits and writes with zero exterior and parked faces. Each holder counts four continuing records ABCD per sweep. Start before A in the supplied stationary line of least duration in N or P. The ninth cut separates nine holders of charge 0 or +1 from an upper or lower companion at 1557806862. The full ten stay neutral.

The earlier [one-holder beat](../row_15/nine_meter.md#one-terminal-reading) between these two lines gives |θ| = .012761 ± .00039 radians per sweep. This is an independently observed candidate scale. The P line minimizes stationary duration among 1,260 signed directions in its held sector. The duration difference has magnitude .189704 and a different signed ordering. Neither calibration establishes the lightest free charged excitation. We ask whether the transfer strength changes around either number. The choice of delay distribution followed exploratory calculations.

On one arm restore the end contact on the first C, then hold for n sweeps. On the other hold n sweeps first and restore it once on the last C. Compare at count 4(n+1). For the reference, replace the restored contact by the [booked full exchange](matched_return.md) including its electric visit. Keep a coherent equal choice of the two times with calibrated relative phase zero and no other record of the choice. Count a bright output **and** a change to the other specified companion, per original attempt. In particular a positive companion counts as a miss. At n=0 simply read transfer. The clock, controller and schedule choices are supplied.

For the accepted component y of one opening, held sweep V on the destination and launch multiplier λ, the two amplitudes are Vⁿy and λⁿy. The probability is their squared sum divided by four. With θ the angle of a destination line relative to λ, let μ give each line the squared projection of y. Degenerate lines contribute together. Then

    bright(n) = ∫ (1 + cos nθ)/2 dμ,     transfer = ∫ dμ.

This compares two actual crossing times with the same final reader. No destination line preparation enters these probabilities. A retained arm label would remove the cosine.

## A short test of a general monotone change

Write B for the booked measure and A for native. Test the hypothesis dA = T(t) dB with t = 1 − cos θ, where T is monotone in either direction over the whole folded band. T compares **squared transfer amplitudes** including any effective dressing of the opening, with propagation held fixed. This allows arbitrary steps and smooth changes. Extra native lines with no booked support, an angle-sign dependence at equal t, or reversals of trend fall outside the test.

Write b, s for booked transfer and bright(1), and a, h for the corresponding test rates. The determinant

    C = 2(as − bh)
      = ∫∫_{v>t} (v−t) [T(v)−T(t)] dB(v) dB(t)

has one sign throughout its integral. Put l = 1/14000 and r = 1/4. Suppose B(t ≤ l) ≥ L. Restrict the integral to t ≤ l and v ≥ r. There v−t ≥ v−r and the positive part of v−r integrates to at least ∫(v−r) dB = 1.75b − 2s. Consequently

    |T(r)−T(l)| ≤ |C| / [L (1.75b − 2s)].

The interval covers folded magnitudes from .01196 to .72273 radians per sweep, including the whole beat uncertainty. At exact zero determinant the gain must agree across every pair of supported frequencies up to sets of zero weight. With errors, the bound controls the variation anywhere between the two cuts. It needs no model for the distribution of unobserved lines.

**Short calibration.** One may supply just the [previous two-line reference](sector_clock.md#which-lines-enter). Its sign score Z gives a booked weight |Z(0)|² since moving the booked exchange through D changes only a scalar phase in the accepted direction. At 10⁻⁶ error per real score, subtract √2 × 10⁻⁶ from the modulus before squaring. Even a single sweep puts |θ| below .0025. Using this weight alone for L and the rate errors below, the variation is below .00092 from N and .00025 from P. This version uses the selected destination reference.

## Remove that reference with a randomized delay

Use weights w = (1,2,…,256,256,…,2,1) and normalize them to sum one. Define

    W(θ) = |Σⱼ wⱼ exp(ijθ)|²,
    D(θ) = (1 − 14000 t) W(θ) ≤ 1[t ≤ l].

Indeed 0 ≤ W ≤ 1 and the multiplier is negative outside. The cosine coefficients of D are a probability law on delays 0 through 512. The [integer check](test_folded_gain.py) multiplies the autocorrelation by the three Laurent coefficients 7000, −13999, 7000 and folds opposite delays together. All resulting numerators are positive and sum to 4,328,587,264 before normalization. Draw one delay per attempt. Twice the randomized bright probability minus transfer is ∫D dμ, a lower bound on the low-frequency transfer weight. The longest trial uses 2,052 counts. This bound requires neither spectrum enumeration nor a minimum line spacing.

| Launch | Booked b | Native a | Booked s | Native h | Booked low weight at least | Native low weight at least | Maximum monotone change |
|---|---:|---:|---:|---:|---:|---:|---:|
| N | .069642 | .034800 | .035916 | .017947 | .0000256 | .0000128 | .000247 |
| P | .083061 | .041505 | .056821 | .028393 | .0000476 | .0000238 | .000278 |

Allow 10⁻⁹ absolute error per probability including preparation, phase control and rounding. The receipt gives trillionths. Subtract three errors from each low bound. The high factor exceeds .031 for B and is also positive for A. The tests take the largest absolute determinant at the corners of the rate boxes. These are required simulated resolutions, without a shot-count claim.

## Prediction and failure control

The [joint end visit](matched_return.md#why-propagation-cancels-in-the-effective-action) multiplies the booked output by a single complex factor for either fixed direction on every accepted ordering. Its squared modulus is the earlier N opening ratio .499698076. Thus multiply each booked bright probability by that ratio, without fitting either delay or the reverse launch. Both predictions in each direction agree within 2 × 10⁻¹² at nominal precision. This source proof gives the fixed coefficient. The determinant tests how much frequency dependence the observer reports alone would allow in the monotone class.

Halve the exchange coefficient only when holder 1557806851 is positive during the visit. Even calibrating its own total transfer separately in each direction misses bright(1) by over .00005. C is below −.000027 from N and above +.0000085 from P. A common monotone gain in the two directions fails. This control detects sensitivity to a bystander without interpreting it as running.

The experiment concerns one opening, the held propagation and this frequency convention. A common change of phase for the destination can shift the apparent threshold. Whole turns, repeated open propagation, other sectors and the physical onset of a scale-dependent coupling remain unresolved.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -m "$m.folded_gain"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_folded_gain"
~~~
