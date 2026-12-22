# Can a distant charge read the phase of a photon polarization?

Two disjoint charge circuits on the side-four Wilson–Maxwell box distinguish coherent combinations of the two circular source preparations. Their single-time local pointers measure phase, and a device that measures the input and prepares a replacement reproduces their complete records. Adding field-wide number measurements distinguishes quantum transfer on the selected finite instrument. It gives 10,696 correct polarizations in 10,696 accepted trials with matching analyzers. [Charge circuits](../../../../candidate_laws/interval_echo/openwave/photon_identity/quantum_transfer/README.md) · [Local counts](results.json) · [Detector comparisons](detector_audit.json)

Call the two circular winding preparations R and L. The source sets their amplitudes before its four paths separate. The two X settings use (R ± L)/√2, and the two Y settings use (R ± iL)/√2. At the far circuit a two-port mixer reads the corresponding combinations of pointer ports 1 and 3. Each observer also records the two other ports. Define the contrast as the receiver's plus-minus probability difference for the positive source setting minus that for the negative source setting. The local source herald is pointer zero. Each setting enrolled 2⁴⁹ simulated trials. [Instrument and analysis](measure.py)

| Input and receiver basis | Contrast given source herald, ×10⁻⁶ | Contrast per original launch, ×10⁻¹⁰ | Random-turn contrast given herald, ×10⁻⁶ | Zero-wait contrast given herald, ×10⁻⁶ |
| --- | ---: | ---: | ---: | ---: |
| X | 1.366 [0.922, 1.809] | 2.229 [1.505, 2.953] | 0.110 [−0.333, 0.553] | 0.109 [−0.333, 0.552] |
| Y | 1.353 [0.910, 1.797] | 2.208 [1.484, 2.932] | 0.204 [−0.239, 0.647] | 0.083 [−0.359, 0.526] |

The displayed interval endpoints are rounded. The unrounded intervals in the receipt cover all reported contrasts simultaneously with at least 99% probability under the simulated sampling law. Each signed response equals the probability of selecting either measured port times the conditional mean sign within those ports. The bounds propagate exact binomial intervals for both factors, with a Bonferroni allowance across the 48 inputs to the interval calculation. The source herald probability is 0.0001632133. Switching off the source coupling gives zero heralds. Every source failure and receiver outcome enters the count table. [Full precision and all control arms](results.json)

For source pointer k, a physical quarter turn multiplies each circular component by exp[−i(m − k)π/2], with m = +1 or −1. The two factors have opposite signs. An equal random choice of identity or quarter turn therefore preserves every definite-winding outcome law and cancels the cross term for every superposition. This conclusion holds for all receiver measurements on this rotationally symmetric box. The live X and Y records exclude this particular loss of coherence. At zero wait the ideal contrasts are about 8.4 × 10⁻⁹. The finite occupation cutoff and transverse projection allow an equal-time response.

In a separate calculation with field-wide number counters, the source herald gives one quantum with probability 0.9999999822275 on each of the six input polarizations. Requiring one emitted quantum and vacuum after the far circuit gives two equal polarization-transfer amplitudes to a relative operator-norm tolerance of 10⁻¹². Their common squared magnitude is 5.55126 × 10⁻¹¹ per original trial. The local-pointer experiment traces over all field occupations. Both calculations use the specified transverse dispersion, charge coupling, shared axis and controlled paths.

## Can a detector that measures and prepares a replacement match the records?

With the field unread, a 32-outcome measurement on the incoming path qubit suffices. For each of the four source-pointer results, two outcomes return receiver port 0 or 2. For the remaining receiver ports, normalize their map by its input acceptance effect. Let B be its output on the maximally mixed input and D its response to half of a Pauli matrix. Measure one of the three Pauli axes at random on the accepted input, and send the receiver a replacement pointer with density matrix B + 3D or B − 3D according to the sign. The 24 replacement states are positive. Their smallest eigenvalue is 0.49688 at wait four. Undoing the input normalization in the measurement effects gives a normalized 32-outcome measurement for every original start. [Construction and operator checks](detector_audit.py)

Linearity on the identity and three Pauli matrices proves the reconstruction formula for arbitrary inputs. The computed operator residual is below 2 × 10⁻¹³ on that basis, including both complementary receiver ports. Any analyzer on ports 1 and 3, any postselection on the recorded flags and the original X and Y contrasts consequently admit this rival at the stated precision. With source pointer zero and either selected receiver port, the six-state matching fidelity is 0.500693 at a rate of 5.33881 × 10⁻⁸ per original launch. This result applies to the single-time receiver and the indicated port mixings.

### What the additional number measurements certify

In a separate simulated enrollment, the source embeds one of six equally likely polarizations in the same four paths. The far analyzer chooses one of the three axes independently. After the source circuit, a trusted source-pointer and field-wide number read selects pointer zero and one quantum. Following free evolution and the reverse charged circuit, a second global number read selects vacuum. The receiver accepts the fixed subspace of ports 1 and 3 and reads its chosen axis there. Projecting on that subspace commutes with every analyzer. Only the input travels through the test channel. The replacement strategy has access to neither a classical preparation label nor the receiver's choice of axis.

For a measure-and-prepare branch with input effect E and replacement qubit ρ, the six-state mean correct probability on matching analyzers is [tr(E) + tr(Eρ)]/6. The mean acceptance probability is tr(E)/2. Since tr(Eρ) ≤ tr(E), the correct rate is at most two thirds of the accepted rate. Summing over all accepted branches permits arbitrary input-dependent losses. The identity follows by summing the six Pauli eigenprojectors in antipodal pairs. It uses one copy of a calibrated qubit and an acceptance rule common to all analyzers. The theorem tests the complete filtered operation with the trusted field-wide counters. A local absorption test would need an independently calibrated local success flag. [Finite six-state branch bound](../JointRecords.lean) · [Six-state benchmark in a physical qubit experiment](https://arxiv.org/abs/1404.4369) · [Simulated counts for every setting](detector_audit.json)

| Operation | All accepted / 2⁴⁹ original trials | Correct / accepted on matching axes | Correct fraction, simultaneous 99% interval |
| --- | ---: | ---: | ---: |
| Four units of Maxwell flight | 31,691 | 10,696 / 10,696 | [0.99927, 1] |
| Random quarter turn in flight | 31,260 | 6,910 / 10,386 | [0.64968, 0.68071] |
| Zero wait | 179 | 54 / 54 | [0.86577, 1] |
| Source off | 0 | 0 / 0 | Undefined |

Subtract two thirds of the matched accepted rate from the matched correct rate, counting all 2⁴⁹ original trials in the denominator. The live excess is 6.3333 × 10⁻¹² per start, with simultaneous 99% interval [6.1173, 6.5406] × 10⁻¹². The random turn gives an interval containing zero. The zero-wait apparatus also passes the fidelity test on its much rarer successes. The increase in acceptance after four units distinguishes flight from that equal-time overlap. Separate exact binomial intervals bound total success, matched success and conditional accuracy in each arm. [All failures, unmatched axes and uncertainty calculation](detector_audit.py)

## Which gauge-boson assignments do these records support?

| Candidate | Identified record and discriminating experiment |
| --- | --- |
| Photon | On the supplied Maxwell box, the number-selected instrument exceeds the measure-and-prepare bound. In registered Interval Echo, the neutral seam written by a repaired dipole on uniform material has an exactly factorized free evolution. With an independently prepared receiver, conditioning on any source-only outcome leaves the receiver independent of the source phase. The replay checks all 33 uniform-load memory columns. A native candidate must carry two such polarizations between distinct charge-calibrated stations and exhibit the massless dispersion on the same material. [Native seam and mobile-matter control](../../../../candidate_laws/interval_echo/openwave/photon_identity/native_emission/README.md) |
| Gluon | Eight traceless directions act on a calibrated bound-pair colour triplet. A propagating octet would require a source and receiver that resolve the adjoint response, including its non-Abelian interaction, in colour-neutral scattering. [Bound-pair colour currents](../../../interval_echo_gauge/README.md) |
| W⁺, W⁻ | The doublet currents give exact conjugate unit charge steps on the supplied weak dictionary. A common charged spin-one line, with equal width and conjugate decay channels, would connect the two directions to a carrier. [Charged-current dictionary](../../../../../Lean/Screen/ChargedCurrentDictionary.lean) |
| Z | The specified neutral current reads $T_3 - Q \sin^2\theta_W$ up to its coupling. An energy scan of several calibrated chiral channels must resolve a common neutral spin-one line with the corresponding relative strengths. [Neutral-current dictionary](../../../../../Lean/Screen/NeutralCurrentDictionary.lean) |

There is an exact ambiguity in a current-only experiment. Enlarge any internal current register by a two-site position register. Every internal instrument acts as I ⊗ J. A stationary position and a unitary that swaps the two sites give identical records for every sequence of these internal instruments, including postselection. From a localized source, a distant position measurement has probabilities zero and one in the two constructions. A current algebra alone therefore leaves even the arrival probability undetermined.

Run the replay from the repository root.

```sh
.venv/bin/python -B -m model.experiments.interval_echo_defect_catalogue.particle_search.gauge_bosons.measure
.venv/bin/python -B -m model.experiments.interval_echo_defect_catalogue.particle_search.gauge_bosons.detector_audit
```
