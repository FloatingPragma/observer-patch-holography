# Local guide measurements at every indexed strict birth

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

A fresh calibrated collider measurement weighed the prepared weak-lower stock at every one of **621,942** catalogued strict births. The two release boards give the same local guide inertia within the simulation's sampling uncertainty. Every row has new source-specific opening, detector and calibration counts. The detector measures the charged stock on a ten-port guide inside its receiving observer. How an entire formed defect travels freely through other observers' reconstructed fields remains a separate measurement. [Complete register, archive hashes and exact guide definitions](local-guide-register.json)

| Board | Indexed births tested | Entropy-odds inertia, joint 99% interval | Independent direct exchange inertia, joint 99% interval |
| --- | ---: | ---: | ---: |
| Level 13 release | 43,806 | 1.001711 [1.001109, 1.002313] | 1.001612 [1.000280, 1.002947] |
| Level 202 slice release | 578,136 | 1.001652 [1.001486, 1.001817] | 1.001675 [1.001308, 1.002043] |

The values are in guide mass units \(\hbar\tau/a^2\). The five-point curvature estimator on a ten-port ring has exact finite-spacing mass **1.0016746**. The corresponding registered continuous-momentum band has inertia **1**. The between-source central 95% ranges of the entropy-odds estimates are 0.9714–1.0337 and 0.9711–1.0338 respectively. These ranges describe variation across individual finite-shot experiments. The much narrower table intervals propagate the pooled binomial uncertainty. [Register replay and source lookup](local_guide_register.py) · [Physical units and curvature estimator](../openwave/row_02/GUIDE_INERTIAL_MASS.md)

## Which stock was weighed?

For each birth, the source descriptor contains both agreeing endpoint words, strict decision, rank, port, weak collar and chart. The vacancy-to-single endpoint supplies the receiving observer. Depending on the recorded words it can be either the indexed source or its partner. On a fresh weak-singlet replay, an upper result at the opposite endpoint tags the lower stock at the receiver. A native internal swap carries it from the receiving mouth to the selected inward port. A supplied compact projector retains it with probability 1/3. An address read reopens the same inward port with conditional probability 1/3. Every indexed receiving port and projector column passed the exact chart checks. Of 16,384 opening replicas per source, the lowest accepted count was 803 on Level 13 and 782 on Level 202. [Original indexed sources and the nine coverage predicates](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data/catalogue-birth-coverage.json) · [Compact stock preparation](../openwave/row_02/COMPACT_LEPTON_TAG.md)

Begin the guide at that inward port and move next to the birth mouth. Use the lexicographically first simple ten-port cycle following native internal seams that excludes the other two mouths. All 18 chart-and-entry choices have such a cycle. This rule uses only the certified cell geometry and chooses the route before producing any detector readings. The other internal couplings and all intercell links are held during the guide comparison. No exterior data are needed. Of the tested Level 13 sources, 43,540 belong to complete-footprint source records and 266 are supplemental. On Level 202 the counts are 576,998 and 1,138. Respectively, 43,731 and 577,724 have both birth endpoints in the reporting core. Coverage and conclusions apply to the indexed releases. [Local ring records](local-guide-register.json) · [Separate two-source intercell-guide experiment](../openwave/row_02/COMPACT_LEPTON_TAG.md)

After opening, each addressed stock is available to the ten registered translation sectors with conditional projection probability 1/10 per sector. The detector simulations issue equally sized cohorts of regenerated, accepted preparations at each momentum. Each sector gets 16,384 groups at every birth. The Poisson sequence offers three comparisons per addressed bond on average. Each comparison uses a newly prepared replica. The number of groups with zero odd outcomes supplies the momentum odds. Every source has its own independent one-unit calibration and direct odd-comparison cohorts at the four nearby nonzero momenta. The simulator samples exact binomial sufficient statistics using each link's Born odds. The counts are fresh collider measurements and the archived formation supplies their native address. [Detector protocol, calibration and entropy response](../openwave/row_02/GUIDE_ENTROPY_INERTIA.md)

The uniform guide applies the same exchange generator to each identified stock. The source catalogue contains distinct footprints, orientations and formation partners. Here the stock, reference, links and generator subjected to the inertia comparison are deliberately equivalent. Distinct field species or different composite excitations require detectors that distinguish their freely released modes. The one-stock comparison supplies an indexed baseline for those experiments.

## Inspect an individual birth

The binary files contain one row per indexed source in ascending unsigned native address. The schema and both compressed and expanded SHA-256 hashes appear in the JSON manifest. The lookup joins the counts back to the certified native birth descriptor. It returns both endpoint words, the chosen ring, opening counts, the per-source calibrator, every sector's zero-click reading, four direct odd counts and both inertia estimates. For example, Level 13 indexed birth 166 gives entropy inertia **0.99364** and direct inertia **1.01474**. [Level 13 per-source counts](local-guide-l13.bin.gz) · [Level 202 per-source counts](local-guide-l202.bin.gz) · [Manifest and packed types](local-guide-register.json)

From the reverse-engineering-reality root with the sibling large-defect-collider checkout, run

```sh
python -m model.candidate_laws.reciprocal_seam.particles.local_guide_register --lookup l13 166
python -m model.candidate_laws.reciprocal_seam.particles.local_guide_register --verify
```
