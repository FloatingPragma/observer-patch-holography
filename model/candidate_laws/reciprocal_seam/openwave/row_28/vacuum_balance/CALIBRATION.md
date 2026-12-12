# One-appointment comparison with a calibrated response

This is a secondary calculation on the same receipt. The nine-record filter has an absolute coefficient sum above 10¹³. Its propagated bounds at 10⁻⁸ per probability are inconclusive. A matched thermal control changes a conditional hit probability by more than 5×10⁻⁶ at some appointment on each pair. Both facts were known when choosing this test. No blind result is claimed.

Retain the 10⁻⁸ error and compare the **first** appointment of all three pairs, the shortest positive wait. Use the known response of that pair on the same chart, quantified by the gap in log visibility between the calculated thermal control and the calculated ground calibration. This choice supplies the oscillator frequencies and couplings, in exchange for higher sensitivity. The comparison is with the conditional prediction on this calibrated channel. Also compare the first interval with the envelope from the two hypotheses allowing arbitrary coupling weights. Never replace the original filter decision.

With β₀ = √(80πP), any zero-mean equilibrium Gaussian at 0 < β ≤ 21 with these same frequencies and couplings has excess log attenuation above ground at least 0.4 times the excess at β₀. The ratio of Bose occupations at one frequency φ is bounded below by

$$
\frac{e^{β₀ φ}-1}{e^{21φ}-1}
= \frac{β₀}{21}\frac{\int_0^1 e^{t β₀ φ}dt}{\int_0^1 e^{21 t φ}dt}
\ge \frac{β₀}{21} e^{-(21-β₀)π/3}>0.4.
$$

The positive response weights maintain the bound. Allow 10⁻⁸ per hit probability in each of the two calibration banks and in the bank being tested. A lower bound on the thermal attenuation above the upper bound of the registered attenuation decides this narrower comparison. Record any overlap. Check that the thermal control itself is never excluded by this rule. A calibrated envelope is conditional on that channel's declared absolute coupling. A thermal channel with arbitrary weights can match a single positive visibility by rescaling.

## Independent response from the optical comparison

The two computed controls above use the same simulator as the registered calculation. To avoid relying on the registered contrast to calibrate its own prediction, reconstruct the response also from the [four-loop receipt](../optical_area/readings.json), without using the pair visibility, chart file or action unit. This calculation is retrospective. Recover each weight from signed loop launches using the recorded inversion and the discrete c2 area alphabet. Check every other launch. Read the first pair phase and use the registered electric factor to normalize the response. On this band the zero-mean thermal forecast multiplies each positive term of the ground prediction by coth(21φ/2) or more. Compare both to the measured log visibility. Retain 10⁻⁸ per conditional probability and pad the independent coefficient calculation by 10⁻¹⁰. Try the same reading after the change of step without redoing the optical calibration, and repeat with the marked target. Require any inconclusive reading to be reported. The all-word first appointment is admissible only if it agrees across all spectator labels.
