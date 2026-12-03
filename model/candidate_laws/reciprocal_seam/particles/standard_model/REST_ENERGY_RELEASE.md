# What excess energy survives opening the guide?

The electron benchmark is the **rest energy** $m_ec^2=0.51099895069$ MeV, about $8.1871\times10^{-14}$ joules. $0.51099895069$ MeV/$c^2$ is the equivalent rest mass. In the tests below, assigning that benchmark to a particular simulated excitation fixes a conversion. The other energies, the observer's held-out phase readings and whether the excitation arrives remain independent of that assignment. [Particle Data Group lepton masses](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## Open a native cell while retaining the source preparation

The registered Level 13 births at 1,002,002 and 1,014,048 supplied the observation geometry and the recorded gateway to each partner. In both charts the receiving cell has a ten-port cyclic path around the gateway pole and the opposite pole. Begin with the charged weak preparation used in the cluster study, with all other bonds held. Open the other twenty bonds. The continuation follows the largest phase-line overlap at each of 32 opening steps within the same symmetry sector. We also test a sudden opening and a separately prepared lowest line. A selected line is a conditional spectral preparation, so its energy need not be the total energy after a sudden opening. [Original cluster spectra](COMPOSITES.md) · [Code and counts](rest_energy_release.py) · [Machine-readable records](rest-energy-release.json)

The stationary observer supplies an empty-cell comparison and then counts unequal occupancy and odd exchange on the original and newly opened bonds. Separate X/Y phase comparisons measure the vacancy-to-excitation frequency. The new acquisition uses $2^{26}$ replicas per bond channel and $2^{21}$ per quadrature. For a single stock, building the intact-cell Laplacian separately gives the full energy operator $40+L/2$, with lowest energy 40. The initially guided stock after a sudden opening has mean 40.5. Its continuation under the opening steps selects an energy-43 line. These three readings describe distinguishable preparation procedures on one cell.

The stock-count calibration uses the same signed exchange instrument throughout. For the released singlet at rest the four bond contributions are about 27.622, 0.962, 36.537 and 3.099 native units. The released quartet's corresponding readings are 26.740, 1.522, 53.481 and 3.045. These are the exact instrument expectations, with independent simulated counts in the record. The intact-cell vacancy has zero for all terms.

## Candidate equations and outputs

Let $C$ be the observed sum of contrast probabilities and $X$ the sum of odd-exchange probabilities. The declared instrument's measured energy is

$$
G=8\Delta C+\Delta X
$$

where each difference is relative to the matched vacant preparation. Separate the two contributions on the held and opened bonds as $(8\Delta C_g,\Delta X_g,8\Delta C_o,\Delta X_o)$. The sudden energy ledger is $G_{\rm sudden}=G_{\rm held}+\langle H_{\rm opened}\rangle_{\rm before}$, each term vacancy-subtracted. The selected line adds the change of the conditional energy readout on preparing that line, $G_{\rm selected}=G_{\rm sudden}+(G_{\rm selected}-G_{\rm sudden})$. This accounts for the preparation difference. It gives no measured emitted radiation or heat.

The following are conditional rest-energy assignments in MeV when the singlet pair anchors the electron. The numbers would be the corresponding conditional masses in MeV/$c^2$.

| Equation or preparation for $G$ | Single | Triplet pair | Singlet pair | Symmetric triple | Symmetric quartet |
|---|---:|---:|---:|---:|---:|
| Held guide, $8\Delta C_g+\Delta X_g$ | 0.456 | 0.483 | 0.511 | 0.483 | 0.483 |
| Released contrast only, $8\Delta C$ | 0.319 | 0.510 | 0.511 | 0.575 | 0.639 |
| Released exchange only, $\Delta X$ | 0.377 | 0.365 | 0.511 | 0.507 | 0.575 |
| Sudden-open energy mean | 0.296 | 0.489 | 0.511 | 0.559 | 0.621 |
| Selected released line, $8\Delta C+\Delta X$ | 0.322 | 0.501 | 0.511 | 0.571 | 0.635 |
| Lowest energy in the opened cell, separately prepared | 0.301 | 0.495 | 0.511 | 0.575 | 0.639 |

Contrast-only and exchange-only are diagnostics. Their individual contributions are measurable, and the actual declared law weights both. More generally, every common **nonnegative** linear weighting of all four released bond terms gives the quartet between **0.495 and 0.809 MeV** with the singlet anchor. After normalization, the quartet-to-singlet ratio is a weighted average of the four individual ratios, with nonnegative weights proportional to each contribution to the calibrated singlet. This rules out all reweightings of that class on these preparations. Negative cancellations, additional fields, nonlinear functions and different physical preparations are outside this bound. Binding can also be recorded as $B_n=nG_1-G_n$. Subtracting that measured binding energy from the separated constituent energies recovers exactly $G_n$.

For the recoil test the phase differences at cyclic rotation index 1 set a common coefficient in $E(K)^2=G^2+c^2 K^2$. We then hold that coefficient fixed and predict index 2 and the other preparations' phase shifts. None of the six rules gives a common shell on either chart. The tracked single even has its index-1 line below its index-0 line. Using separately prepared lowest lines leaves the common-shell test unsuccessful. These angular translation labels are a declared momentum proxy in this finite instrument. The comparison does not independently calibrate physical momentum or the actual speed of light. [Lean mass-shell identity](../../../../../Lean/Geometry/MassShellKinematics.lean#L70) · [Phase intervals and alternate anchors](rest-energy-release.json)

## Ask the neighbour what arrived

[The confinement follow-up](STATIONARY_PAIR.md) tests the original two-stock launch and a stationary control on the two source cells with the exterior open.

Keeping all the interior links open, each run then enables only the booked gateway to the partner cell and records how many of its tagged stocks the partner receives. The second cell begins empty. There is no drive during the measured release. Closing the gateway gives zero transport because each home occupancy commutes with its closed-cell generator. The empty preparation gives zero on the same readout. Across the two charts, at exposure 4 the single arrives in about 38% of trials. An intact triplet pair is found 83 and 70 times at exposure 12, respectively, out of $2^{21}$ trials per chart. There were no intact quartet detections at any sampled exposure. In exposure 12 on the first chart the partner recorded 215 one-stock and one two-stock outcome. This is evidence of partial arrivals on that geometry rather than of a persistent four-stock carrier.

The initially selected singlet gave zero arrivals. Its source line had zero support at the original gateway, to numerical resolution. The gateway operator annihilated the prepared line within $10^{-9}$, which explains why increasing the detector count would give the same null. As a control, rotate the preparation within the intact cell so that its largest local occupancy touches the same gateway. The rotation preserves the cell energy. The partner then sees **1,248 and 1,216 one-stock arrivals** at exposure 1, with zero detections of both stocks together. This isolates a detector-contact false negative. An intact singlet pair crossing still needs a matched positive control.

From the repository root, run the replay with the sibling LDC fixtures available.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.rest_energy_release --verify
```
