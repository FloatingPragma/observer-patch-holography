# A signed chamber test for the three apertures

**One calibrated detector gives a numerical target for the proposed two-component light source.** For at least one pair of mouths, reversing the installed grating from −8 to +8 should change the signed chamber reading by more than **21,600 converter units** at the fourth dwell per normalized chamber preparation. The original twelve routed preparations predict zero under a phase-only transfer. The aperture and chamber measurements were made on separate apparatus. This comparison predicts what a common experiment would have to resolve. [Aperture premise](../README.md) · [Chamber calibration](../../../../energy_closure/optical_sum/README.md)

## What was measured

* At 160 each mouth admitted \(q=1/12\) of the enrolled releases. Each pair admitted \(2q\). In the 96 shutter comparisons the single-mouth successes occurred on three different release settings.
* On the bounded Level 202 chamber, the two optical standards occupied adjacent radial bins 31 and 32 (zero-based) with equal magnitudes and the same or opposite signs. Ada and Bea each received the unresolved signed responses. Subtracting the opposite-sign code from the same-sign code at the four dwells gives **19,661, 39,321, 58,983 and 78,643**. The resulting initial-slope gain \(g=B_+-B_-\) lies between **0.297995 and 0.302023** in chamber units. Earlier grating-work measurements at 8 and 16 independently bound \(|\sin\theta|\) between **0.47881 and 0.48011** at setting 8, consistent with the installed radial spacing \(1/16\) and \(\theta=8/16\). [Optical books](../../../../energy_closure/optical_sum/books.json) · [Grating-work calibration](../../../../energy_closure/README.md)

## The held comparison

For a new common source, suppose the three mouths contribute stable vectors \(a_i\) in at most two complex dimensions. Measure the same unconditional singles and pairs, with shutters removing only their own contributions. Then \(\|a_i\|^2=q\) and \(\operatorname{Re}\langle a_i,a_j\rangle=0\). For the ordered pairs BC, CA and AB write \(y_{ij}=\operatorname{Im}\langle a_i,a_j\rangle\), with the first vector conjugated. Their normalized Gram matrix has determinant zero, so \(\sum (y_{ij}/q)^2=1\). At least one pair has \(|y_{ij}|\ge q/\sqrt3\). [Derivation and sharp example](../README.md#a-test-for-a-new-source)

Map the two mouths of each pair to the two calibrated adjacent bins, preserving their relative phase and any shared component index. Apply the identical chamber response to each component and sum. The measured s and d channels are outputs of the dipole detector. A transfer of two incident components would require a separate calibration, including relative phase. Require a common measured transmission \(f=2q=1/6\) into the bin pair per enrolled emission, count misses, and retain the original source’s matched admission ticket. In the calculation the transferred vectors have the single-mouth norms and inner products above. This transfer, the coherent new source and a common work calibration are open premises. Selecting a chamber state from a recorded mouth label would answer a different question.

Let \(D\) be the difference between the density matrices of the same-sign and opposite-sign chamber standards. Its off-diagonal entries are one and its diagonal is zero. On an admitted exposure the upper off-diagonal entry before the grating is \(\overline{\langle a_i,a_j\rangle}/f\). The grating multiplies the second bin relative to the first by \(e^{\pm i\theta}\). Thus the density difference, **+8 minus −8**, is
\[
 \Delta\rho_{\rm admitted}=-\frac{2\sin\theta\,y_{ij}}{f}\,D .
\]
This gives the signed change of every fixed linear detector reading at each finite dwell, including the mounted overlap quadrature. **The same pair** must exceed these four conservative absolute gaps in normalized code units.

| Chamber dwell | 1/32768 | 2/32768 | 3/32768 | 4/32768 |
|---|---:|---:|---:|---:|
| Minimum held difference | 5,350 | 10,800 | 16,200 | 21,600 |

These bounds include half a code of rounding and the calibration’s numerical allowance of \(10^{-8}\) per original or held quadrature at gain \(2^{31}\). The proposed experiment also needs uncertainty for sampled emissions, darks, gain drift, unequal transmission and loss. Include those before using a lower bound to reject the hypothesis. For an unconditional signed mean multiply the admitted response by its measured transmission, assigning zero on a calibrated no-load exposure. The existing [acquisition](../../../../energy_closure/optical_sum/native.py) uses normalized real input vectors. The argument uses the **difference** of the two readings, which is proportional to a real calibration matrix. Individual complex-input readings can have even powers of dwell. If a nonzero real overlap is allowed, the difference also contains an imaginary off-diagonal term. Calibrate both imaginary-phase standards or bound that term before applying the finite-dwell thresholds.

## An independent prediction for work

The matrix of the chamber’s kinetic energy has hopping \(J=-128\). Its expectation on \(D\) is \(2J\). The optical slope on \(D\) is the measured \(g\). Consequently the optical-slope and grating-work differences on the **same preparations**, including any common throughput, obey
\[
 \Delta S=\frac{g}{2J}\,\Delta W .
\]
The signs are opposite. The work is the change of chamber energy made by its grating. For the held pair, the bounds per enrolled emission are \(|\Delta S|>0.01372\) and \(|\Delta W|>11.79\) chamber units. Subtracting the same zero-grating energy from both energy readings leaves this work difference unchanged. Any fixed diagonal shift of the output Hamiltonian cancels in the **slope** contrast because the populations are matched. A shift can change the finite-dwell calibration words, which must be remeasured on a changed detector. Changing the hopping can change the ratio. [Radial Hamiltonian and grating signs](../../../../energy_closure/acquire.py)

A positive reading that follows the input through a fixed, independently calibrated transfer would measure relative aperture phase and work on the same prepared mode. A count that merely arms a preloaded chamber can give its own optical signal. [Two spill controls](loading/README.md) exceed the normalized work threshold with zero coherence on the intended bond. The [matched-flight control](../../crossover/README.md) already gives one receiver the same work from the angular source and four donors. Controls need the original route ensemble, separate single mouths, a documented direct load and reversal of the receiver reference at fixed source. A transfer into two physical polarization components and a carrier frequency versus independently measured energy would require additional comparisons.

Run `python3 -I -S -B compare.py` here. The [standard-library reader](compare.py) reconstructs the aperture rates, decodes both observers’ original calibrations and checks the signed density identity, rounding and lower bounds. No new exposure is claimed.
