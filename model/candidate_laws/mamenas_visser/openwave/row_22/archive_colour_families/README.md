# Quark and hadron comparisons on the level-202 slice

Of the **200,079,200** local faces in **10,003,960** recorded owners, **75,042,456** have one mark and **75,026,603** have two. **9,666,004** owners have both kinds of face. The seam census finds **150,069,059** opposite-sector edges. These readings define where to place a joint detector without reference to mass. [Census and complete detector counts](records.json.gz)

The mass-blind screen reads every reported sector word and tests each of the echosahedron’s 20 local triangular port faces and 30 local seams. The four assayed owners are the center and its three certified neighbors. At each owner the reader takes the first one-mark face and the first two-mark face in sorted port order wherever they occur. It also takes the first opposite-sector edge of each selected face. The center supplies a one-mark face. Each neighbor supplies both face classes. No target mass, polarization click or fitted threshold enters enrollment. [Replay and selection](measure.py) · [S3 run and assigned gateway topology](../../row_11/large_slice/aws_1000_sweep_run.json)

## What the two stations compare

The source excerpt contains all 4,000 owner-sweeps of public booking bytes and both original click words. It comes from ETag-pinned byte ranges of the run archive. Reconstruction regenerates all 96,000 original click bits from the preparation, posted turns and registered draws. The two independently seeded assay stations add simulated local colour-tag measurements at sweeps 1, 48 and 1,000, for 42 station panels. They set each analyzer using the recorded public turn at its port. The supplied determinant and its classically permuted mixture share uniform one-port marginals and the same tagged sectors. The supplied trace pair and its dephased mixture share their marginals and sectors too. The archived turn transcript is held fixed on each arm. The controls test the detector’s ability to distinguish a joint correlation under those turns. [Full counts and source excerpt](records.json.gz) · [Recorded formation operations](../../../../../experiments/mamenas_visser_formation/dynamic_slice.py)

| Comparison | Native archival preparation | Matched loss-of-coherence control | Supplied positive control |
| --- | ---: | ---: | ---: |
| Three-port determinant fidelity | ≤ 0.015814 | ≤ 0.238745 | ≥ 0.936745 |
| Two-port trace fidelity | [0.324184, 0.344120] | [0.323793, 0.343337] | ≥ 0.992545 |
| Dark-click probability against either nontrivial centre phase | ≥ 0.402224 | — | 0 of 65,536 per bank |

Both stations reconstruct the trace-pair fidelity using the four conjugate-basis sets of equal-tag counts. Station A bounds the determinant probability from four common-basis banks of equal pairs and all-distinct triples. Station B estimates it from all 64 basis triples. The intervals allow simultaneous 99% counting coverage conditional on the recorded history, source and comparison settings. The triplet order comparator collects independent bright/dark counts at each nontrivial cube root. The supplied phase calibrates the detector. The held test uses the odd and even sweep-ordered port turns of each enrolled constituent. This comparison supplies a coherent order switch and a uniform readout reference. [Pair readout identity](../../../../../experiments/mamenas_visser_family_measurements/quarks/README.md) · [Face readout and product-branch theorem](../../../../../experiments/mamenas_visser_family_measurements/nucleons/README.md) · [Centre-phase readout identity](../../../../../experiments/mamenas_visser_family_measurements/family_discriminators/quarks/README.md)

## Implications for identification

- **Quarks and antiquarks.** On a one-mark reference, the clear and marked constituent tags are −1/3 and +2/3 material units. A two-mark reference gives −2/3 and +1/3. The observer records establish the material tag on the assayed constituents. They leave the common electric calibration and weak flavour discriminators undetermined. The registered zero-charge one-triplet turns lie in SO(3). A coherent order test on a uniform triplet has dark probability at least 5/12 against either nontrivial centre phase. This applies to every native word in this encoding and prevents assigning a scalar nontrivial colour-centre phase to those one-triplet operations.
- **Mesons.** The matched coherence control resolves the supplied internal trace correlation. Product preservation bounds the trace fidelity of any native prep on the registered product-input, single-port history by 1/3, including in a differently aligned analysis frame. A meson identification requires a source with conjugate material couplings, binding or resonant propagation on the same pair, and calibrated production or decay records.
- **Baryons and antibaryons.** The one-mark triples read 0 or −1 against the one- and two-mark references. The two-mark triples read +1 or 0. The determinant positive control resolves a genuine three-port internal correlation with these same sector tags. On the native product preparation the finite product-branch implication gives determinant fidelity at most 1/6 for any face or other three enrolled ports at every sweep, even with classical feedback or selection by their words. A physical baryon assignment requires an independently calibrated charge or baryon-sensitive read, spin and a binding or decay measurement on the same excitation. Larger collective encodings and a law that supplies joint operations on delivered material have different premises. [Finite witness and species comparisons](../../../../../experiments/mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md)

## Replay

Run from the RER root. The retained excerpt is sufficient to reproduce the observer comparison banks. Pass the original topology NPZ and the little-endian archived `words` member with `--topology` and `--words` to recheck the exhaustive census and exact cohort. The reader reconstructs the complete ordered owner-address digest as well as the word and topology digests. [Archive retrieval and byte layouts](../../../../../../docs/research/LSS202_DATA.md)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families.measure
```
