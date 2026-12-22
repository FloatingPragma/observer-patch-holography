# What the Mamenas–Visser records fix about strong-sector masses

The two native nucleon workload hypotheses miss the measured neutron-to-proton mass ratio under either one-point calibration. The controlled quark singlet meter resolves its full grid of supplied pair gaps. An exact offset ambiguity leaves the individual dial costs undetermined. On the 10M formation instrument, branch rephasing preserves the complete observer records and changes any assigned sector energy zero. [Held comparisons and source digests](results.json) · [Executable reduction](compare.py)

## Held nucleon comparison with either anchor

The level-13 cell-0 experiment preserves both the one-mark and two-mark sector references. The original comparison assigns the two-mark face to the proton and uses its measured rest energy, 938.27208943(29) MeV, as the scale. The held neutron rest energy is 939.56542194(48) MeV. The reciprocal test uses the neutron as the sole anchor. It compares the same dimensionless measured workload ratio to a second rest-energy reading. The intervals below envelope both laboratories’ 99% counting intervals at the CODATA central anchors. Anchor uncertainties propagate separately and are below 0.000001 MeV in every entry. [Original detector and fit results](../../../../../experiments/mamenas_visser_family_measurements/nucleons/mass/README.md) · [CODATA 2022](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf)

| Assumed proportional workload | Proton anchor, held neutron in MeV | Neutron anchor, held proton in MeV |
| --- | ---: | ---: |
| Sum of squared mismatch | 986.00–989.21 | 891.19–894.09 |
| Sum of endpoint rotation angles | 1088.05–1094.37 | 805.55–810.23 |
| Endpoint angles with the commutator removed | 1066.43–1073.25 | 821.40–826.65 |

The same ratio fails in both directions. A different single mass anchor with the same zero-intercept rule cannot change this result. The native joined-versus-separated battery experiment measures zero connected work on its same-history preparation. Its supplied three-body contact resolves a three-quantum breakup threshold. A breakup threshold compares two material configurations. Absolute rest energy needs a comparison to a common vacuum or a calibrated recoil on a verified mass shell. [Breakup control and identifiability](../../../../../experiments/mamenas_visser_family_measurements/nucleons/mass/README.md)

## Held quark singlet meter lines

Both labs’ retained detector counts were decoded again. Each of the 36 possible row-and-column calibration choices uses eleven lines and predicts the other 25. All 1,800 held integer-grid comparisons match across both labs and all choices. The supplied line on CE moves from 18 to 21 meter spacings when an extra contact is installed, while the native arm with the work meter disconnected has zero discharges and a simultaneous per-setting upper bound of 0.000419. All line predictions refer to the supplied additive production instrument and its clock. [Original work and colour records](../../../../../experiments/mamenas_visser_family_measurements/quarks/mass/README.md)

Each measured line is \(E_{ij}=a_i+\bar a_j\). The design has rank 11 and a one-dimensional null direction \((+1,+1,+1,+1,+1,+1,-1,-1,-1,-1,-1,-1)\). For example, setting the first probe dial to 2 or to 3 changes the fitted probe ratio \(a_C/a_A\) from 5.5 to 4 while producing every same pair energy. Fitting one identified dial could fix this offset only with an independent energy unit and the validated additive or binding model. The archive has neither an absolute quark mass reading nor a flavour-labelled colour-singlet production or scattering record that can be matched to a physical mass definition. [Rank and offset replay](results.json)

The PDG 2026 mass conventions specify the comparison targets. The \(\overline{\mathrm{MS}}\) values at 2 GeV for up, down and strange are \(2.16\pm0.07\), \(4.70\pm0.07\) and \(92.9\pm0.7\) MeV, respectively. The charm and bottom figures are \(1.2729\pm0.0045\) and \(4.186\pm0.006\) GeV in \(\overline{\mathrm{MS}}\) at their respective running masses. These five errors use PDG’s 90% confidence intervals. The top value from directly reconstructed event kinematics is \(172.60\pm0.27\) GeV. Its cross-section-based and pole determinations have separate definitions. A native quark comparison must match both the extraction observable and the mass scheme before any numerical identification. [PDG 2026 listings](https://pdg.lbl.gov/2026/tables/rpp2026-sum-quarks.pdf) · [PDG quark mass review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-quark-masses.pdf)

## Exact condition on the 10M records

The central owner and its three neighbors supply 132,000 recorded booking masks across all 1,000 sweeps. The replay enumerates 315 distinct ordered seam settings and compares all 630 sector-conditioned branch maps before and after two independent phase changes. The largest entry discrepancy in the density-map representation is below \(2.3\times10^{-16}\). The Lean theorem `every_record_event` gives exact equality for every complete classical record under such changes, including adaptive bookings. `RecordMass.descent` requires any asserted mass to agree for preparations or presentations with identical measured records. An assigned energy zero that varies under the tested freedom fails that condition. The two phase choices are independent. Anchoring an energy in one sector leaves the other sector’s energy zero free unless observers can compare both to a common physical reference. [Same archive cohort](../archive_colour_families/README.md) · [Branch phase proof](../../row_02/BranchPhase.lean) · [Record quotient theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

For an identified massive carrier, `mass_shell_increment` gives the rest energy \(E_0=(c^2p^2-\Delta E^2)/(2\Delta E)\) when a nonzero observed energy increment and physical momentum satisfy the shell relation on the same branch. An empirical use needs a shared arrival, independently calibrated physical momentum and energy units, and an energy increment with apparatus work accounted for. The archived booking masks and polarization clicks supply none of that joint recoil comparison. More reads of the same archive format leave the exact phase ambiguity in place. [Finite mass-shell implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.mass_calibration.compare
```
