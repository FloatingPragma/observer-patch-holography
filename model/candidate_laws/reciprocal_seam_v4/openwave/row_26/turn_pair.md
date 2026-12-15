# Two wavelengths can cancel refraction in the registered family

**If the exchange angle stays fixed, one angular comparison at each of two pitches suffices for the release coefficient.** One pitch leaves a free gradient. Three can recover both spatial and clock contributions. The two-pitch choice targets only their combination that governs initial free fall.

[Local launches and controls](turn_pair.json) · [Calculation](turn_pair.py) · [Independent Hamiltonian check](test_turn_pair.py) · [Price relation](../row_23/guide_price.md) · [Independent gradients](turn_medium.md)

## 2a · Select the two settings

Use the same paired phases, charged holders 1207 through 1237, clock stops 1, 2 and 4 including waits, and recorded frequencies as in [the four-pitch test](turn_medium.md). Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep all misses. On separate copies use [one sharp transfer and an exchange bit](../row_23/guide_price.md) for the two-port calibration. The exchange angle agrees with π/4 on all three local electric settings there. Extrapolating a fixed exchange angle to every point of a smooth guide is a distinct assumption.

Take \(k_1=.5\). Hold the target \(h=(1-r^2)/r^2\) fixed at each radius r in de Sitter units. In each preparation use the independently calibrated dispersion to choose \(k_2\) **before** asking for bearings. Here \(b=dp/dc_0\) at fixed exchange. Put
\[
 z(k)=\frac{1-b(1-\cos k)}{k\sin k},\qquad
 \frac{h-\alpha(k_2)}{z(k_2)}=\frac{h-\alpha(k_1)}{z(k_1)} .
\]
The residual changes sign between 2.5 and 3.04 in all four cases. The first-pitch launches are reused. Independent fringes, returns and currents agree with the chosen branch at every setting. Use the full precision in the receipt.

| Electric setting | Target h | Second pitch | Weight on first | Weight on second |
|---|---:|---:|---:|---:|
| −1 | 15 | 3.012789 | −.974442 | 1.974442 |
| 0 | 15 | 3.012850 | −.974983 | 1.974983 |
| −1 | 3 | 2.705455 | −.203448 | 1.203448 |
| 0 | 3 | 2.705771 | −.203543 | 1.203543 |

## 2b · What to predict from the angular readings

Use the [isotropic propagation assumptions](turn_medium.md), the short branch and the envelope [momentum calibration](pitch_origin.md). Average the two phase signs at each pitch. Fixed exchange gives \(P=-bC\), so \(L_i=-A+\alpha_i B+z_i C\). A single \(L_i\) cannot isolate a geometric change from arbitrary C since \(0<b<1/2\) and \(z_i>0\) inside the band. But with \(w_1=z_2/(z_2-z_1),\ w_2=1-w_1\), the tuning equation gives
\[
 w_1L_1+w_2L_2=-A+hB.
\]
At fixed r with independently uniform proper units this has exactly the [matched first variation](turn_slope.md). Multiply its drive derivative by \(r^3/\sqrt{1-r^2}\) and compare with the independently normalized entropy change \(\Delta W/(4\pi\eta\Delta x)\). The weights are signed arithmetic on separate records. No postselection is involved.

**Checks.** With calibration fixed the signed sum costs less than three times the larger absolute slope error. Recompute pitches and weights for each changed calibration. A residual coefficient error costs \(|B|\,|\sum w_i\alpha_i-h|+|C|\,|\sum w_i z_i|\) for normalized weights. A spatial exchange change can leave an additional coefficient multiplying \(P+bC\) between 1.90 and 9.68 on these examples. The independent Hamiltonian control changes the detuning and then the exchange. Only the latter survives. Use [four pitches](turn_medium.md) when both can vary.

The Level 4 observations calibrate the launches. They do not include a crossing of the pulse's exterior. [Unknown proper unit changes](../row_27/turn_clock.md) and ordinary material refraction have different controls.
