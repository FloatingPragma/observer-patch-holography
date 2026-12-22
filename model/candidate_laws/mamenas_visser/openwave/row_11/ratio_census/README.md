# A shared-scale census for three charged-lepton masses

No triple in the registered five-appointment native spectrum or the four measured optical returns has the observed charged-lepton mass ratios under a common unit. The separately monitored guide control can resolve the hierarchy. Only its independently reoriented chart admits a common conversion at the archived counting precision. The three constructions keep separate clocks, sources and calibrations.

| Fixed dictionary | Scope of screen | Compatible with all three physical mass bands |
| --- | --- | --- |
| Registered native five-appointment spectrum | All 3,317,040 ascending triples of 272 distinct positive lines from 1,488 addressed transitions | **0**. An independent interval-quaternion calculation bounds the ratio of any two lines by 89.888013. |
| Independent optical mass reads | All four ascending triples from ports 4, 2, 10 and 1 of level-13 cell 0 | **0**. Even the largest enclosing ratio across all four ports is below 2.409261. |
| Monitored cyclic-service guide, mesh 64 | Preserved daughter-role order on each of three separate chart prescriptions, using both stations and both moving windings | Fixed level 12 and fixed level 13 are incompatible. The reoriented chart admits a common conversion in **[2619.23376, 2619.26520] MeV per chart gap**. |

The physical comparison uses the reported standard uncertainties around \(m_e=0.51099895069\), \(m_\mu=105.6583755\) and \(m_\tau=1776.93\) MeV/\(c^2\). They enclose \(m_\mu/m_e\) in \([206.768278142,206.768287275]\) and \(m_\tau/m_e\) in \([3477.189135211,3477.541388602]\). For a physical mass interval \([L_i,U_i]\) and a positive chart gap interval \([a_i,b_i]\), a compatible scale belongs to \([L_i/b_i,U_i/a_i]\). The screen intersects all three scale intervals, so both ratios use the same electron line and every species uses the same unit. The exact span bound excludes the entire native search at once. [PDG 2026 lepton table](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf) · [Independent native interval certificate](../../../../../experiments/mamenas_visser_family_measurements/charged_leptons/mass/interval_spectrum.py)

The native lines come from the fixed registered dictionary of incident-seam masks, sectors and transition orders at sharp contrast, with the same number of appointments for every word. That scan bounds this local frequency dictionary. The optical screen tests all combinations of the separately weighed positive circular returns, with each port's optical interval enlarged to enclose both stations' intervals. It uses the independent optical records and their original source attachment. The two screens leave other material preparations and dynamical mass observables open. [Native spectrum and scope](../../../../../experiments/mamenas_visser_family_measurements/charged_leptons/mass/README.md#what-a-native-frequency-search-can-resolve) · [Four returned sources and independent weighing](../../row_03/weighed_return/README.md)

The monitored guide control uses raw dimensionless gaps ordered by the previously recorded daughter roles. It intersects the four gap intervals for each role within each chart, without combining the three chart prescriptions. The reoriented control establishes compatibility after allowing a common conversion. Its selector and spatial guide are supplied. The historical conversion used a separate fixed-level-12 muon reference, and the native direct-service control puts the three tag frequencies on the same line. The common-unit fit therefore supplies no species identity or free mass attachment on the archive. [Monitored guide records and direct-service control](../../../../../experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/README.md)

Read-only replay from the RER root. The script checks the archived input digests, replays the independent interval span certificate, and prints all four optical triples and the separate monitored-guide comparisons.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.ratio_census
```
