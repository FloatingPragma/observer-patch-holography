# Can the charged-lepton mass spectrum be read from defect repairs?

Reciprocal Seam gives observers a bond repair-work reading for every complete footprint on the two released cuts. On Level 202 a single positive calibration of that reading could produce at most an eightfold mass ratio among the 12,253 lower-only candidates. Even allowing an arbitrary offset and a separately weighted site meter fails to reproduce the three charged-lepton masses if every lower-only candidate must receive one of the three masses. A local strict birth is a particular preparation and a particular set of observer records. Many such preparations can realize the same detector response. [All-candidate audit](../candidate_identifiability/README.md) · [Definitions of both repair-work readings](../DATA_DICTIONARY.md)

## Two repair-work meters

Let $S$ be the site repair-work reading in whole gaps and $B$ the bond repair-work reading in half-gaps. Could $E_0=d+aS+bB$ assign every charged-compatible footprint on one board a value in the electron, muon or tau reference window and produce all three species? Each board gets its own three free coefficients. The references below use the uncertainties quoted in the lepton summary. [Particle Data Group](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

| Observer records | Level 13 | Level 202 |
| --- | ---: | ---: |
| Complete footprints scanned | 39,823 | 528,330 |
| Footprints with lower Z and no upper Z at a receiving observer | 891 | 12,253 |
| Largest allowed total spread of assigned energies, if every candidate lands in a reference window | 1.08 MeV | 1.44 MeV |

On both boards, named candidates occupy the four consecutive meter pairs $(1,1),(1,2),(1,3),(1,4)$. With four outputs and three windows, two must share a window. The distance between those two outputs is at least $|b|$, so $|b|$ is bounded by the widest reference interval, 0.18 MeV. The independent line $(1,3),(2,4),(3,5),(4,6)$ gives the same bound for $|a+b|$. Write the proposed energy as $d+(a+b)S+b(B-S)$. On Level 202, $S$ spans four units and $B-S$ spans four. Its total variation is at most 1.44 MeV. Even the closest two reference windows are separated by more than 105 MeV. Using three exact target values instead of windows makes both coefficients zero. The receipt includes the source IDs and multiplicities on each line. [Inputs, witnesses and interval proof](work-spectrum.json) · [Exact comparison](work_spectrum.py)

This exclusion applies to the specified assignment across the full lower-only catalogue. A selection based on additional measurements, a nonlinear contribution, or energy accumulated during subsequent propagation poses a different question. Each payout was reconstructed on a matched replica of an individual forming repair. Maintenance per unit of an observer's clock would require repeated work readings through the tagged lifetime.

The finite proof takes two empirical premises. The named four-point lines occur in the catalogue, and the tagged meter values lie inside the reported coordinate ranges. Its pigeonhole and span lemmas then bound every affine assignment on the tested board. [Lean proof of the slope and span bounds](WorkSpectrum.lean)

## What the twelve-port family band can distinguish

The finite family theorem selects a rank-three band when the family factor occupies a complete faithful nonuniform band of least cost. To count three families of propagating matter, the band must also be attached to the appropriate material and field action. A Level 13 cell-clock assay has measured the gap of this band. Identifying its three modes as particle generations requires a family-sensitive observation on matter. The conditional gauge and action grammar permits three independent complex three-by-three Yukawa matrices. The grammar alone therefore leaves the charged-lepton singular values free. [Family theorem and its premises](../../../../../../../Lean/Screen/SMStructureAdequacySurface.lean#L694) · [Matter attachment and mass couplings](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L248)

On the registered cell, the 60 proper rotations have four orbits on ordered pairs of ports. An invariant matrix has four independent entries. The four independent matrices $I,A,A^2,A^3$ span this space, where $A$ is the native adjacency matrix. On the lowest nonuniform band $A$ acts as $\sqrt{5}$ times the identity. Every rotation-invariant linear operator of this one-cell type therefore gives one value throughout the band. This is an exact finite statement about the specified carrier. [Native rotation and commutant proof](../../../../../../../Lean/Screen/A5Commutant.lean) · [Exact band projectors](../../../../../../../Lean/Screen/A5FamilyBand.lean)

We tried a directional comparator that counts occupation at three distinct ports with equal strength. Restrict the sum to the selected band. Its three response levels are the eigenvalues of the three-by-three submatrix of the band projector on those ports. We checked all 220 possible choices, grouped by proper rotation. All six registered material port frames give two distinct levels, one simple and one double. Of the 220 triples, 60 split into three distinct levels. Even allowing a common offset, arbitrary scale and either sign, their largest ratio of total span to smaller adjacent gap is 3.32418 rounded up. The reference ratio $(m_\tau-m_e)/(m_\mu-m_e)$ exceeds 16.89370 across the comparison windows. Thus changing the three addresses alone cannot reproduce the measured hierarchy in this instrument. [Every port triple and the reference interval](family-band.json) · [Exact construction](family_band.py)

What if the three ports have different strengths? We allowed one positive gain per port at zero common baseline and used all three measured lepton masses to determine the gains. For ports 0, 2 and 8 the fitted gains, in ascending order, are 7.468765, 531.651887 and 6993.276846 MeV per unit occupation. All six orderings give the same three masses with the full detector. With that ascending order fixed, disabling port 8 predicts levels of 0, 1.489521 and 133.290642 MeV. This supplies an independent setting at which to challenge the assignment. A native derivation would have to establish the gains and their order independently of the mass inputs, and show that this operator weighs the tagged matter. [Fitted values and all three mask predictions](weighted-mouths.json) · [Inverse calculation and uncertainty bounds](weighted_mouths.py)

## Reading rest energy on the original tag

The released bond meter stores the payout from changing the sharp loads during a specified repair. A separate exchange-energy instrument is sensitive to the coherence of the forming pair. The recoil audit shows which measured energy changes when observers record one end or change the shared contact. It also shows that one freely fitted relativistic rest energy and one linear momentum calibration fail on three modes of the commissioned one-stock circuit. [Same-source comparison and dispersion test](../recoil_identifiability/README.md)

The named Level 202 formation in footprint 4293383343 paid half a bond gap. On fresh preparations using the same facing ports, the probability $p$ of a singlet click predicts both the open pair's mean exchange energy $2.5+p$ in exchange gaps and its transfer-current difference $(1-2p)\sin(0.4)$ after opposed pulses. Independent readers agreed for the strict pair, the recorded-end pair and the symmetric control. Holding the shared contact made all three pair energies compatible with 2.5 exchange gaps. This experiment locates a preparation-dependent energy contribution at the measured seam. Its energy belongs to the whole pair on the specified instrument. [Twelve replays and the original per-seam bond repair-work readings](../recoil_identifiability/work-and-exchange.json)

For the original excitation, prepare a tag in the apparatus rest frame, record the calibrated momentum $p$ lost by an actuator, account for momentum absorbed by its support and surroundings, and recover the same free tag in a stopping-work meter. With a positive kinetic gain $K$ and the calibrated timelike mass shell, $E_0=((pc)^2-K^2)/(2K)$. A second kick tests the first inferred $E_0$. This measures inertia without a gravitational experiment. To establish a bond-work origin, use births with different bond repair-work readings and the same site payout, and compare their independently weighed $E_0$ under a predeclared predictor. Two opposite kicks on a phase reference and a later internal-stock count already discriminate preparations. A free mechanical recoil and its stopping work are still missing on these native tags. [Recoil inference](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L34) · [Named release and stopping comparisons](../threshold-recoil.md) · [Same-tag weak and colour receipts](../tagged_property_audit/README.md)

One separate mass relation gives a numerical comparison. The balanced circulant premise together with the observed electron and muon masses and the observed mass ordering yields 1776.969027 MeV for the tau. The premise class has measured-target ancestry. The certificate verifies the conditional postdiction and its controls. Establishing that same balance on a tagged Reciprocal Seam family would supply new physical evidence for using the relation here. [Conditional comparison certificate](../../../../../../../code/particles/runs/leptons/koide_balance_comparison.json)

## A named Level 202 recoil comparison

We selected three single-seam dipoles from 3,608 eligible original Z/Z receipts. Each had one site gap, the same seam orientation, command, chart, port slots, raw and corrected detector outcomes and receiving journal byte. A second join after selection found identical surrounding face readings. The recordings differ in bond repair-work. The choices below were frozen without a recoil reading. [Original addresses, receipts and selection rule](bond-panel.json) · [Panel reconstruction](bond_panel.py)

| Bond repair-work in half-gaps | Level 202 footprint | Role |
| ---: | ---: | --- |
| 1 | 4717998063 | Weigh to fit |
| 5 | 4643798175 | Weigh to fit |
| 2 | 4644033891 | Weigh independently to test the prediction |

Call their independently weighed rest energies $E_1$, $E_5$ and $E_2$, with subscripts denoting bond payouts. Any affine work-to-rest-energy rule on this matched class predicts $E_2=(3E_1+E_5)/4$. The inference requires the freely recovered momentum and stopping work described above. A result with $E_1=E_5$ would test reproducibility while giving no resolved dependence on bond work. A nonzero difference that predicts the withheld measurement would establish an association on this class. Generalizing it to other preparations requires the applicable finite implication.

From the reverse-engineering-reality checkout with the sibling collider checkout present, verify the spectrum comparisons with

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.spectrum_test.work_spectrum --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.spectrum_test.family_band --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.spectrum_test.weighted_mouths --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.spectrum_test.bond_panel --cache /tmp/oph-candidate-audit --verify
```
