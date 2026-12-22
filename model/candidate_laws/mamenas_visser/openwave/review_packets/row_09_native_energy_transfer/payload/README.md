# A source-linked clock-gap transfer

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD.**

On a retained comparison contact, observers record a source dropping from its excited clock mode to its ground mode while the receiver rises by the same gap. For an excited-source preparation the complete joint-event probability is 1/2 in either triplet. A cold source gives zero, and a separate specimen receiving the ordinary product service gives zero. Retaining the SWAP-comparison outputs supplies the transport: disabling the repair turn leaves the level-transfer probabilities unchanged. [Preparation and controls](PROTOCOL.md) · [Complete probabilities and simulated counts](results.json)

| Measured reference | Sector 0 | Sector 1 |
| --- | ---: | ---: |
| Native clock gap per commissioned seam tick | 0.880436706031 | 0.336296896761 |
| Source ground, receiver excited, hot source | 1/2 | 1/2 |
| Same event, cold source | 0 | 0 |
| Same event, separate delivered specimen | 0 | 0 |
| Same event, retained outputs with repair turn disabled | 1/2 | 1/2 |
| Receiver's excess conserved sector charge | 0 | 0 |

The X/Y Ramsey banks measure each positive gap independently of the transfer counts. Both simulated laboratories retain every sign and every local level, including the other-sector outcomes, on all original starts. The full retained instrument commutes with the sum of the two identical commissioned clock Hamiltonians and with total sector charge. The exact joint-record calculation also fixes the selected event's energy balance; conservation of a mean alone would not establish that event-level statement. [Finite implication and domain](PROOF.md) · [Lean ledger identities](TransferLedger.lean)

Dephasing the source's g/e coherence preserves the complete cross-sign/source/receiver level table. The source self-comparison tape distinguishes the preparations at intermediate populations and is retained in the receipts. The receiving level readers admit incoherent energy hopping. The positive energy-transfer conclusion does not depend on choosing between these alternatives.

This closes a restricted, positive antecedent: the same contact has source-dependent energy delivery and zero excess of every conserved one-port meter q₀P₀+q₁P₁, relative to the same-sector ground reference. The energy zero is fixed separately in each sector on this seam. It is not an absolute creation energy, a rest mass, a full-menu passive vacuum, or an established electric-current dictionary. This source does not use the passive reservoir's supplied vertex, and its result does not transfer to that reservoir without a bridge.

For OW-09, a finite implication identifying this same excitation's physical current and light-mass domain would close the corresponding premises without directly resolving the final charge or mass. The neutral-current slot theorem concerns its declared electroweak representation; it contains no map from these clock-gap records to that representation. The mass-bound theorem requires a same-product mass-shell relation and energy/momentum bounds. These are the exact interface premises to establish. [Neutral-current theorem](../../../../../../Lean/Screen/NeutralCurrentDictionary.lean) · [Conditional mass bound](../../observer_metrology/decay_products/ProductRecords.lean)

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_09.native_energy_transfer --check
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_09/native_energy_transfer
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/row_09/native_energy_transfer/verify.py
cd Lean
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_09/native_energy_transfer/TransferLedger.lean
```

The counts are seeded draws from the calculated finite law. No physical laboratory acquisition is represented.

The standalone equation replay reads only [frozen native coordinates](INPUT.json) and the local receipt. It imports no candidate or research producer. It reconstructs every branch, the energy/charge commutators, all 24 complete AA/AB level laws and both Ramsey calibrations. Its largest probability difference from the archived twelve-decimal receipt is below 5.4×10⁻¹³. `--require-full` exits unsuccessfully because the scoped result supplies no full OW-09 clearance.
