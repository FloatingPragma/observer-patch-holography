# Weigh the same tagged stock from thermal odds

On two Level 13 source replays, a thermally prepared collider weighed the tagged weak-lower stock at **42.75 and 43.63** in the compact chamber. After release onto independently enrolled guides, the same stock weighed **15.90 and 15.71** at zero current. The earlier coherent clocks measured **42.96 and 42.95**, then **16.02 and 15.99**. The entropy readout recovers the support-dependent energy under a specified thermal preparation. The native histories supply the births and bookings. An independently realized physical equilibrium and its chemical potential would be needed to infer particle mass from those histories. [Fresh thermal counts](compact-thermal-weight.json) · [Independently recorded energies, clocks and tag-release observations](COMPACT_LEPTON_TAG.md)

## What the two detectors compare

Use the two previously addressed Level 13 recipients, 1014049 and 1014051. In a matched preparation each collider admits a vacant chamber or one charged weak-lower stock, without the parked neutral witness. The isolated 48-port chamber has 49 accessible states in this preparation. The 18- and 30-port guides have 19 and 31. The compact ray has exchange eigenvalue 3 and five sharp contrast bonds of 8 units. The zero-current guide ray has exchange eigenvalue zero and two contrast bonds. The same older edge and phase meters independently identify energies 43 and 16. [Source, preparations and independent work and phase readers](COMPACT_LEPTON_TAG.md)

Fresh synthetic bath replicas were prepared with probabilities proportional to \(e^{-\beta H}\), at two declared temperatures and zero chemical potential. A coherent comparison identifies the tagged ray within its energy eigenspace. Mere membership in a degenerate energy level would count several distinct rays. A different pair of charged energy levels, excluding the tagged level entirely, serves as a thermometer. For their multiplicities \(d_l,d_h\), measured counts \(n_l,n_h\) and calibrated separation \(E_h-E_l\),

\[
\widehat\beta =
\frac{\log(n_l/n_h)-\log(d_l/d_h)}{E_h-E_l},
\qquad
\widehat E_{\rm tag}=
\frac{\log(n_{\rm vac}/n_{\rm tag})}{\widehat\beta}.
\]

The tag energy does not enter this thermometer fit. Each of the eight bath panels has 4,194,304 simulated readouts. The intervals propagate binomial odds for both the thermometer and the tag comparison, with simultaneous 99% coverage. The table uses \(\beta=1/16\); the warmer \(1/32\) panels also contain the separately measured energies within their intervals. Selecting a Gibbs bath using the commissioned Hamiltonian calibrates the detector and checks its implementation. Whether the native screen independently selects that bath is an additional experimental question. [Full spectrometer counts, thermometer indices and interval calculation](compact_thermal_weight.py)

| Preparation | Gap from thermal odds | Joint 99% interval | Saved edge energy | Saved clock frequency |
| --- | ---: | ---: | ---: | ---: |
| First compact stock | 42.75 | 41.26–44.33 | 43.052 | 42.960 |
| Second compact stock | 43.63 | 42.08–45.27 | 43.016 | 42.951 |
| Same first stock, 18-port guide | 15.90 | 14.56–17.48 | 16.000 | 16.020 |
| Same second stock, 30-port guide | 15.71 | 14.13–17.65 | 16.000 | 15.986 |

## Which entropy measures energy?

Let \(\sigma\) be the normalized reference. Move probability \(\epsilon\) from the vacuum to the identified ray while preserving all other preparations. For \(\rho_\epsilon=\sigma+\epsilon(P_{\rm tag}-P_{\rm vac})\), modular energy satisfies the finite identity

\[
 S(\rho_\epsilon)-S(\sigma)+D(\rho_\epsilon\Vert\sigma)
 =\operatorname{Tr}[(\rho_\epsilon-\sigma)(-\log\sigma)].
\]

For this particular thermal reference, \(-\log\sigma=\beta H+\log Z\), so the right side equals \(\beta\epsilon E_{\rm tag}\). At the reference, the first derivative of relative entropy vanishes. At finite insertion, the relative entropy term matters. The code recomputes both terms for five insertion sizes on every support. [Finite Gibbs and modular-energy lemmas](../../../../../Lean/Thermodynamics/CollarTemperatureReading.lean) · [Finite-entropy checks](compact-thermal-weight.json)

| Fraction of available vacancy probability moved, \(\beta=1/16\) | Compact entropy change divided by \(\beta\epsilon\) | Relative-entropy contribution | Sum |
| --- | ---: | ---: | ---: |
| 0.1% | 42.88 | 0.12 | 43 |
| 10% | 33.86 | 9.14 | 43 |
| 50% | 15.52 | 27.48 | 43 |
| 100% | −4.05 | 47.05 | 43 |

## The extra fact needed by a local observer

An observer who can resolve the entire compact ray inside the recipient cell still reads a local blank whenever the thermal stock occupies a different cell. This changes the local entropy slope. At \(\beta=1/16\), the receiving cell gives **62.66**. Its one-bit occupied/vacant comparison gives **23.50**. An individual dark gateway sees **zero**. Even a whole-chamber occupied/vacant detector gives **−18.63** because it pools all 48 distinct stocks. These calculations trace out the omitted ports or explicitly coarsen the recorded outcomes. The receipt also includes independent sampled sharp-port histograms before and after insertion. [Regional measurement panels](compact-thermal-weight.json)

For a ray wholly supported inside region \(R\), its observed frequency is the same whether read there or on the whole chamber. Its blank frequency differs. Consequently,

\[
 \frac{1}{\beta}\frac{dS_R}{d\epsilon}\bigg|_{0}
 =E_{\rm tag}+
 \frac{1}{\beta}\log\frac{P(\text{local blank})}{P(\text{all blank})}.
\]

The region can recover the full weight with its local mode projector and an agreed exterior-vacancy flag. In the first receiving cell, 3,409,386 replicas were locally blank, of which 997,750 were blank throughout; 67,755 were tagged locally. The measured correction gives **62.694 − 19.661 = 43.034**. The second cell gives **62.551 − 19.681 = 42.870**. These two values use the prescribed temperature. The table above uses the independently fitted thermometer. On a guide fragment the zero-current mode extends outside the region, so this specific local correction requires a larger coherent detector. [Joint vacancy, exterior-stock and local-tag counts](compact-thermal-weight.json)

## What fixes the energy zero?

A grand-canonical reference \(\sigma_{\beta,\mu}\propto e^{-\beta(H-\mu N)}\) has the same within-one-stock temperature ratios at every \(\mu\). Repeating the exact transfer from zero to one stock gives \(E_{\rm tag}-\mu\). Setting \(\mu=8\) gives **35** for the compact stock and **8** on the guides while the independently commissioned clock frequencies are unchanged. Under a second control that retains the thermal vacancy probability but assigns every occupied ray equal probability, the compact detector gives **43.31** and either guide gives **16.98**. This control assigns one common weight to every one-stock mode on each support. Close agreement for an individual mode cannot identify a thermal reference. The decisive physical measurement would establish the reference and its charge-exchange potential independently on the observer interface that carries the excitation. [Chemical-potential and equal-occupancy controls](compact-thermal-weight.json) · [Finite energy-reference ambiguity in the native source](../row_19/LEVEL13_PAIR_ENERGY.md)

From the reverse-engineering-reality root, the checked Level 13 fixtures and existing compact and guide receipts suffice for reproduction.

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.compact_thermal_weight --verify
```
