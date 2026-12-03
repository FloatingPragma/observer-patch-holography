# Trying masses on every tagged candidate

Of 568,153 complete footprints, 26,495 have at least one signed weak Z reading recorded by a third observer. We tested how sensitive their original repair-work readings are to a trial energy per conserved weak constituent. We also calculated the mechanical recoil that would distinguish the trial masses on a free tag. The released catalogue gives zero independently weighed original tags. The compressed table keeps a missing mass blank, alongside the actual bond repair-work reading, detector setting, source, partner and receiving journal byte. [All trial assignments](mass-trials.csv.gz) · [Trial definitions and input digests](scan-results.json)

| Original catalogue | Level 13 | Level 202 |
| --- | ---: | ---: |
| Lower only | 891 | 12,253 |
| Upper only | 981 | 12,323 |
| Both signs | 4 | 43 |
| Three charged-mass trials per observed lower branch | 2,685 | 36,888 |
| Three neutral-mass trials per observed upper branch | 2,955 | 37,098 |

The **79,626** assignments cover every observed branch of every candidate. A footprint with both outcomes contributes six assignments. All **159,252** comparisons of the offset-augmented site and bond payouts reproduced the archived readings. The trial table gives both predictions and the coefficients that determine whether changing this energy can affect the result. The charged trials use the electron, muon and tau reference masses. For neutral branches we chose an illustrative zero mass and two positive masses of 0.01 and 0.05 eV/$c^2$. These choices define test responses and carry no flavour assignment. [Particle Data Group lepton masses](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## What mass changes in the original work records

Test a proposed term $\lambda N_{\rm weak}$ in the energy ledger, where $N_{\rm weak}$ counts weak constituents and $\lambda$ is the trial energy per constituent. Every one of the 49 native repair input columns preserves this count on every nonzero output. A strict formation has two constituents before and two after. A work meter reads a difference, so adding any such term changes the predicted formation payout by exactly zero. The result holds for the site and the enrolled-bond meter, on every marked service. This control tests an additive conserved contribution. Contributions that change the detector dynamics require their own measured responses. On two named Level 202 formations, assigning one or two site gaps to the charged endpoint gave the same original one-gap work reading and all nine held-out storage readings. [Native repair calculation and counterexample](../../NEUTRAL_PAIR_THRESHOLD.md) · [All-candidate scan](scan.py)

There is a conditional energy we can assign throughout the catalogue. Re-prepare one of the **621,942** indexed strict births as the original weak singlet at its two facing ports, give all other ports weak-upper stock, and open the registered homogeneous exchange. Each of the ten adjacent internal seams gives a quarter exchange gap in expectation and the shared seam gives one. The whole pair has **3.5 exchange gaps** in expectation. Recording one end gives 3 gaps and the symmetric control gives 2.5. The geometry audit checks every indexed source, including supplemental sources. Six sources had direct energy acquisitions across 864 apparatus settings. The other values are predictions by the finite implication on the declared preparation. This energy is sensitive to a pair correlation and does not identify a different rest mass for each original charged endpoint. [Exhaustive birth and geometry certificate](birth-energy.json) · [Measured pair and controlled preparations](../recoil_identifiability/README.md)

## Can a common mass explain all the ring clocks?

We re-executed **all 1,584** archived settings. The hash of each register matched its deposited receipt. On each ring, translation determines the signed mode $j$ and a distinct clock gives an interval $[l_j,h_j]$ for the energy above the zero-mode reference. We allowed a different momentum calibration for every circuit and instrument. Within each circuit, one nonnegative rest energy $R$ and one constant positive squared momentum scale $s$ must describe all signed modes if momentum is proportional to translation mode and the energy follows the relativistic shell. The required comparison is

$$l_j^2+2 R l_j \;\le\; j^2s \;\le\; h_j^2+2 R h_j.$$

The search covers the full continuous ranges of $R$ and $s$. Compare every lower limit on $s$ to every upper limit. Each pair imposes one linear inequality on $R$ and their intersection gives all admissible rest energies. Every exclusion lists signed modes whose measurements alone certify an empty intersection. The error budget covers 9,504 quadratures across the register at simultaneous 99% under the specified sampling model. [Every circuit, witness and reference interval](dispersion.json) · [Exact rational feasibility calculation](dispersion.py)

| Preparation on the commissioned ring | Circuits | Circuits admitting a common rest energy |
| --- | ---: | ---: |
| One stock under homogeneous exchange | 18 | 0 |
| Dirac reference with assigned rest energy 0 | 18 | 18 |
| Dirac reference with assigned rest energy 0.45 | 18 | 18 |
| Dirac reference with assigned rest energy 1.3 | 18 | 18 |

Every reference's fitted interval included its assigned value in inverse exchange exposures. The exchange exclusions cover six original mounting geometries across the two boards, with rings of 18, 24 and 30 ports on each. They rule out the common-shell interpretation of these exchange clocks under the stated momentum comparison. An original repair endpoint released in its physical rest frame would need its own momentum and energy collectors. [Single-circuit finite theorem](../recoil_identifiability/RingMassShell.lean)

## A reading that can discriminate the trial masses

At a measured impulse of 1 MeV/$c$, a free target initially at rest on the timelike shell would deliver **611.997, 4.732 or 0.281 keV** of stopping work for the electron, muon or tau trials respectively. At 2 MeV/$c$ the predictions become **1553.249, 18.927 and 1.126 keV**. These two independently measured momenta and the collector readings would directly test a proposed assignment. The zero-mass neutral control instead compares the energy of a moving excitation to $pc$. [Two-momentum trial readings](scan-results.json) · [Three original tags reserved for testing the bond-work relation](../spectrum_test/bond-panel.json)

A separate calibration uses photon backscatter. With a detector bin of 0.2 keV, an independent absolute error bound of 0.1 keV on each energy and a 0.02-radian angular tolerance, we fitted three elastic-recoil controls at an incident energy of 1 MeV. At the held-out 2 MeV setting the respective return bins are **0.2266, 1.9270 and 1.9956 MeV**. All three correct pairings passed and all six crossed pairings failed. The inputs are assigned masses and the detector is a calibration model. Applying it to a native tag requires a calibrated incident photon and a returned photon recorded in coincidence with that same freely recoiling excitation. [Inversions, error bounds and held-out comparisons](recoil-controls.json) · [Native photon-recoil construction](../photon-recoil.md)

From the research checkout, with the sibling collider checkout present, reproduce the comparisons with

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.mass_hypothesis_scan.scan --cache /tmp/oph-candidate-audit --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.mass_hypothesis_scan.birth_energy --cache /tmp/oph-candidate-audit --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.mass_hypothesis_scan.dispersion --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.mass_hypothesis_scan.recoil_controls --verify
```
