# Which spatial mode belongs to each native clock?

**The native two-clock frequency ratio alone does not attach the emitted material to the RER counting-metric Maxwell modes.** A canonical geometric profile places the larger native clock in the smaller carrier eigenband. Using that band's observed period to calibrate a common field step makes the other band exceed the finite stability window. This is a source/profile test, not an exclusion of other measured field dictionaries or mass pairings. [Protocol](PROTOCOL.md) · [Choice ledger](DESIGN.md) · [Complete receipt](results.json)

For each registered seam ij form the three-component row Vᵦ[ij]=rᵦᵢ×rᵦⱼ from that triplet's own native coordinate frame. Exact arithmetic in Q(√5), on all thirty seams and twenty faces, gives

| Native triplet | CᵀC eigenvalue of its geometric profile | VᵀV | Native clock gap |
| --- | --- | --- | ---: |
| Sector 0 | 3−√5 | 20(3+√5)I₃ | 0.880436706031 |
| Sector 1 | 3+√5 | 20(3−√5)I₃ | 0.336296896761 |

Both profiles have rank three and are mutually orthogonal. Changing a face's orientation leaves CᵀC unchanged. Reversing only one incidence entry breaks the relation. Assigning either clock to the other triplet's eigenvalue also breaks the native geometric map, even though the unlabelled eigenvalue and frequency lists are preserved. [Exact profile calculation](__main__.py)

The selected finite consumer requires 2−2 cos γ=h²λ. The two laboratories' existing independent X/Y count intervals imply the following ranges, rounded outwards:

| Comparison | Either simulated laboratory |
| --- | --- |
| h² calibrated from sector 0 | 0.94898 to 0.95265 |
| h² calibrated separately from sector 1 | 0.02126 to 0.02154 |
| Sector 1 stability product using sector 0's clock | 4.9689 to 4.9882 |
| Necessary bound for any real periodic mode | at most 4 |

The incompatibility is a finite theorem consequence of measured source-clock intervals. A downstream radiation measurement is unnecessary for this particular test. The [Lean implication](ModalAttachment.lean) proves the periodic-mode window and the common-step exclusion. The [RER oscillator consumer](../../../../../../Lean/Screen/CarrierModeOscillators.lean) retains its stated counting-metric recurrence. A continuous-time comparison γ²/λ also gives disjoint scale intervals for these same two profiles; a change of time discretization alone does not identify a common scale.

The source clocks are the [complete native-contact Ramsey banks](../../row_09/native_energy_transfer/README.md), reused with their exact receipt checksum. These banks do not measure a thirty-seam spatial field. Mapping a single qutrit's angular measurements to thirty coordinate numbers would supply an angular profile reader; a local radiative field needs its actual distributed source and receiver attachment. The calculation does not identify internal oscillator energy with radiative energy, transfer a photon theorem by matching a ratio, or test every possible native field construction.

From RER:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_08.modal_attachment --check
cd Lean
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_08/modal_attachment/ModalAttachment.lean
```

The producer uses NumPy, SymPy and the registered candidate. Its exact algebra is a runnable finite certificate. The statistical intervals concern seeded draws from the computed law; no physical laboratory acquisition or prospective field prediction is represented.
