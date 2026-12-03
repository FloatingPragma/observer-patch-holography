# Does a charged bound pair admit a recoil mass?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

A weak singlet pair and an independent colour stock produce a clear recoil and energy response on two Level 13 circuits. The joint detector sometimes recovers the two weak stocks in the intact bound band. The measured transfer is specific to the circuit. Opening a single side contact changes the reading sharply, and the bound phase lines fail the held relativistic mass-shell comparison even with the speed conversion and rest energy both free. This rejects a specific recoil-to-mass assignment without needing SI calibration. [Raw joint detection and phase records](bound-pair-collision.json)

The [support follow-up](SUPPORT_RECOIL.md) accounts for the guide-shift change using separate phase probes of the fixed side contact, and resolves an independent support recoil in a moving-mount control. The resulting closure is cyclic and still does not supply a mechanical momentum.

## Prepare a different branch

Use the 18- and 30-port circuits independently verified on Level 13 births at 1002002 and 1014048, with original partners 1014049 and 1014051. Check each external contact against both the surveyed mouths and the original receipt table. The original two code levels can form a weak singlet. Here fresh preparations put that singlet into the lowest bound band of the homogeneous circuit. Its spatial envelope concentrates around one adjacent pair of ports and has a symmetric, finite-width launch spectrum near zero translation. It is not a sharp rest state. A distinguishable colour stock starts opposite it in a short wave packet. Preparation and parking are interventions. In particular the controlled homogeneous collision uses the coil geometry but does not replay the original strict collar dynamics. [Bound band and charge assignments](COMPOSITES.md) · [Exact pair calculation](INDEPENDENT_COMPOSITE_CHECK.md) · [Original route and fixture](../../openwave/row_02/charged-stock-guide.json)

Evolve all three stocks under the same full swap and load-contrast terms during the collision. No phase gradient is applied after launch. Keep the two weak endpoints antisymmetric and the colour label distinct. The receiver compares the compact bound-pair band and the independent colour translation bank jointly. On separate matched preparations it also reads the colour mode without filtering on a bound-pair receipt. A no-collision control evolves the same colour marginal on a separate rail. It retains its original distribution. Reversing the spatial preparation around the pair reverses the colour recoil while preserving the phase energies. The spectrometer separately checks the support of the first six nonzero output modes before using those modes for the mass-shell comparison.

For a representative reference launch centred at mode 3, the sample record is:

| Support and readout | 18-port circuit | 30-port circuit |
|---|---:|---:|
| Colour signed mean before collision, with allowance for aliasing at the sign boundary | 2.959–3.037 | 2.934–3.061 |
| Colour signed mean after collision, with no bound-pair selection | 0.044–0.652 | 1.167–1.527 |
| Bound-pair acceptance after collision | 36.28% | 75.05% |
| Bound-channel clock energy before, above its lowest line | 0.00447 | 0.00448 |
| Bound-channel clock energy after, above its lowest line | 0.01557 | 0.00677 |

The colour measure is in signed guide-mode units and the clock energies are in exchange units. The energy bank conditions on the bound band and uses two Ramsey sine readings on fresh copies without inspecting either momentum label. Using delays (t,2t), the combination ([8\sin(tK)-\sin(2tK)]/(6t)) cancels the leading cubic error in the energy read. The retained energy intervals for these settings have half-width about 0.000106. An independent sum over received band weights agrees. This reports an energy change in the detected channel, not eventwise mechanical energy transfer. The colour-only and accepted-pair energies describe different ensembles unless that conditioning is explicitly included.

## Change one contact and hold out four energy lines

The closed collision conserves the exact translation character of the **entire** three-stock state, modulo the ring length. Restore one real native local side contact, 1002002 port 10 to port 0, or 1014048 port 8 to port 1. The guide shift, extended by fixing the added side port, no longer commutes with the Hamiltonian in either case. On the mode-3 launch the colour signed mean reverses to −2.630 to −2.539 and −1.018 to −0.880, respectively. At the detector the probability that any stock remains off the ring is about 0.115% and 0.090%. The recorded changes in the full distribution of the old shift are far larger than that loss, with total variation about 0.749 and 0.345 including the lost outcome. This identifies a dependence on the held contact even if a downstream detector sees nearly all the material still on the ring. It does not identify a mechanical momentum taken up by the surrounding apparatus.

Independently measure the bound-pair increments (K_j=E_j-E_0) with signed clock and shift quadratures. Use the first two resolved nonzero modes to fit (G,c^2) in (K_j^2+2G K_j=c^2p_j^2), granting the tested identification (p_j\propto j). Keep modes 3–6 withheld. The 18-port and 30-port comparisons pass **0/4** and **1/4**, respectively, under the simultaneous count bounds on each fit family. The third mode on the 30-port ring lies within the uncertainty. Higher modes resolve the disagreement. The result is consistent with the exact long-ring singlet energy shift ((1-\cos p)/32) in the angular phase convention. It does not exclude every nonlinear mapping or another prepared branch.

The experiment supplies independently detectable recoil, bound-channel survival and energy in one controlled preparation. It does not attach the guide's shift to a mechanical momentum in a reconstructed observer frame. Nor does it supply a rest energy that could be predicted from regional entropy. A new comparison needs an independent impulse reference which includes the open contacts or a measured reference frame in which a different branch passes held recoil and energy predictions. Full-cell obstruction in a different two-stock sector (recorded LDC path `science/OPEN_CELL_AND_CONTOUR.md`) · [Prior narrow-guide calibration and positive control](../../spacetime/DISTANCE_RECOIL.md)

From RER:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.bound_pair_collision --verify
```
