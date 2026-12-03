# Which phase belongs to the charged excitation?

**The Level 202 charged weak component gives a coherent phase against an enrolled vacancy on a simulated replica. Its sign follows the signed port pulse. Both proposed rest energies still fit.** The experiment supplies an analyzer for a subsequent free proper-time comparison. [Readings](vacancy-interferometer.json) · [Executable](vacancy_interferometer.py)

The native formation at address offset 1597149965 had partner 1597149967. At its next contact it met 1597149962, a vacancy that remained vacant through primary release. On replicas, an early upper reading by the original partner selects the charged lower component. A lower partner reading selects the neutral upper component. For either selection, the formation collar reads signed contrast +2 and its two coin outcomes each have probability one half. This particular formation mark therefore gives zero information about which weak branch the meter will read. At other Level 202 formations, 269 charge-negative deliveries had three zero face sums at the receiver despite a nonzero incident face sum at their source. Establishing a protected electron flux that travels with the charge requires a different measured enclosure. [Native bookings](core-bookings.json) · [Herald and charge controls](herald.json) · [Vacancy receipt](transfer-weight.json) · [Face walks](../row_01/README.md)

## Measured gauge phase

After primary release, an added charge-conserving half-swap puts the **same** stock in an equal superposition of the two locations. If A contains the stock, B is vacant, and conversely. The assay exposes one location to a signed port turn and then to a turn on its antipodal port. Two fresh sets of replicas recombine the paths with different analyzer phases. An optional marker records which location held the stock. Splitting, exposing, marking and recombining are interventions. The archive supplies the native preparation and the subsequent primary contacts.

Let \(P_p=(I+\mathbf n_p\cdot\boldsymbol\sigma)/2\) on a weak single. Its antipode satisfies \(P_{\bar p}=I-P_p\), so the two booked turns give

\[
e^{-is\theta P_{\bar p}}e^{-is\theta P_p}=e^{-is\theta}I,
\qquad s\in\{-1,1\},\quad\theta=\pi/6 .
\]

The vacuum is fixed. We evaluated both signs for all twelve choices of first port using the compiled weak turns. For the signed relative phase \(z\) between A and B the two analyzer probabilities are \((1+\Re z)/2\) and \((1+\Im z)/2\). Marking the path removes the off-diagonal overlap.

| Exposure on the charged-tag replicas | Predicted sine reading | Simulated positive readings / 32,768 |
| --- | ---: | ---: |
| Park both paths | 1/2 | 16,358 |
| Positive word on A | 1/4 | 8,243 |
| Negative word on A | 3/4 | 24,667 |
| Positive word on B | 3/4 | 24,632 |
| Positive word on both paths | 1/2 | 16,445 |
| Positive word on A with which-path record | 1/2 | 16,513 |

The charged and neutral tags obey the same laws. Using only the charged single-word counts, the predicted sine rates for two consecutive words on reserved ports were 0.07193 and 0.93807. Independent replicas gave 0.06769 and 0.93335. The simultaneous probability half-width across both tags and quadratures was 0.01157 at 99% coverage under the simulation's Bernoulli count law. Including uncertainty of the fitted single-word prediction gives comparison half-width 0.04481. The signed port response and its uncertainty are reproducible in the registered apparatus. [Complete counts and controls](vacancy-interferometer.json)

## A mass discriminator

Let \(g\) be the energy spacing of the work-storage apparatus. Two assignments consistent with all nine prior withheld weight readings give this weak single rest energies \(g\) and \(2g\) above vacancy. Each interference path contains exactly one weak stock. Under a common free elapsed proper time, its hypothesized rest phase multiplies both paths equally and cancels on recombination. Applying a signed gauge exposure at one site gives a differential phase in either assignment. Counting booked pulses can therefore resolve the sector's gauge coupling while leaving its rest energy free. [Earlier matched work and threshold measurements](NEUTRAL_PAIR_THRESHOLD.md)

There is a measurement on which the two assignments disagree. For a freely propagating identified excitation with the proper-time action, arms with a common preparation and reunion accrue a relative phase \(-E_0(\tau_A-\tau_B)/\hbar\) after subtracting the independently measured drive, guiding and boundary phases. The finite Lean theorem proves the phase–proper-length identity along each of its declared sampled frame worldlines in natural units. Applying the identity to the v3 stock requires this same stock to realize the frame-worldline clock or a proved composition along its free segments. Journal rank and the simulated detector hand specify different observables. The hand was parked during the original primary contact used here. [Finite rest-phase theorem](../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366) · [Hand at the named contact](staged-motion.json) · [Clock measurements](../../clocks/UNITS.md)

The spacetime paper gives the corresponding operational relation in ordinary units, \(m_0=E_0/c^2\). On the future timelike mass shell, an independent measurement of nonzero mechanical momentum magnitude \(p\) and kinetic increment \(d=E(p)-E(0)>0\) gives \(E_0=(c^2p^2-d^2)/(2d)\). A rest-frequency measurement requires the angular frequency of the same excitation relative to a physical vacuum and clock, giving \(E_0=\hbar\omega_0\). A stored pulse count or port-drive frequency cannot fix either of these independent energy readings. [Spacetime paper, operational tests](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2414) · [Natural-unit mass shell](../../../../../Lean/Geometry/MassShellKinematics.lean#L70) · [Rest-frame identity](../../../../../Lean/Geometry/MassShellKinematics.lean#L150) · [Internal-clock theorem and antecedents](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L425)

| Independent clock reading | Predicted sine rate for \(E_0=g\) | Predicted sine rate for \(E_0=2g\) |
| --- | ---: | ---: |
| \(g(\tau_A-\tau_B)/\hbar=0\) | 0.50000 | 0.50000 |
| \(g(\tau_A-\tau_B)/\hbar=\pi/4\) | 0.14645 | 0.00000 |

The second row is an instrument-design prediction. To realize it, observers must measure unequal physical proper durations of two coherent routes to a common reunion, calibrate the weight spacing against the clock, and bound all phase shifts from guiding and fields. Exchange the two arms, include equal-duration runs, and reserve a second independently measured duration difference to test the inferred energy and resolve phase aliases. An electromagnetic potential difference would produce its own charged phase, so the control budget must also cover that difference. A successful test determines the excitation's excess rest energy in units of \(g\). Identification as an electron and the separated-copy prediction required by the selected OW-02 route remain distinct tests. [OW-02 experimental criterion](README.md) · [Free-motion and recoil measurements](coasting.json)

From the RER checkout, run

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_02.vacancy_interferometer --verify
```
