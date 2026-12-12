# One recorded conversion in three Level 202 catalogues

**The three entries identify one conversion. None has a booked weak reading.** At every radius the smaller offset B is the catalogue's first endpoint. In the [order comparison](../README.md) A is the initial double, B its partner and C the vacant neighbour. The dense row numbers differ. The native addresses, contact records and electric readings agree.

| Radius and Collider footprint | A, B, C dense rows | Other Z deliveries with the same two electric readings, lower / upper |
|---|---|---|
| [2,582 · 25824708216267](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r2582&id=25824708216267) | 3167887, 3167886, 3167885 | [2,290 / 2,219](https://ldc.floatingpragma.ai/LSS/data/excitations/level202-r2582-electric-weak.json) |
| [3,000 · 30004708216267](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004708216267) | 4869834, 4869833, 4869832 | [3,068 / 3,021](https://ldc.floatingpragma.ai/LSS/data/excitations/level202-r3000-electric-weak.json) |
| [7,904 · 79044708216267](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044708216267) | 64031094, 64031093, 64031092 | [21,623 / 21,306](https://ldc.floatingpragma.ai/LSS/data/excitations/level202-r7904-electric-weak.json) |

At rank 8, A (offset 1569405423) and B (1569405422) retain reciprocal partner slot 1, with receipt bytes 18 and 24. A reads a change of +3 and B reads −3 in thirds of the elementary charge. A's charge goes from −3 to 0 and B's from 0 to −3. The catalogue calls this a single-seam dipole. At rank 30, A and C (1569405421) record 1 and 4 with zero transfer. C remains vacant. All three cuts have disposition `no_terminal_acquisition` on the formation. C is available for a new comparison. It did not receive a product here.

The sharp electric result fits A upper and B lower in the deployed table. The two coins give the same readings. This tells us nothing independently about which weak direction a physical vacuum selects. The last column quotes each Collider survey for **other** sources with first-end primary change and settled charge both −3. Both corrected Z labels occur. The [electric and material instruments](../../../../coupled/ELECTRIC_READERS.md) use separate preparations. These counts neither measure B's label nor add independent samples across nested cuts.

## Bounded replay

Use release `20261203-electric-seams-v1`, seed 2026120202. The [replay](join.py) checks each discovery signature against the [Collider public key and catalogue digests](https://ldc.floatingpragma.ai/LSS/discovery-source.js), each native manifest and both hashes of the one indexed SQLite shard. For this single seam the local part of the footprint ID is three times B's offset plus slot 1. The script gets A and B's rows from that seam and C's row from A's neighbour slot 0. It checks the file sizes and manifest references, then reads 83 bytes per owner across seven material tables. It does not rehash entire bulk tables or recompute the published Z surveys. [Full record with hashes and raw rows](records.json) · [Archive guide](../../../../RUNS.md#local-data-and-collider)

From the research repository, with Python 3.11 or later supporting SQLite deserialization, `cryptography`, and the sibling Collider checkout, run

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
p=model/candidate_laws/reciprocal_seam/openwave/row_01/order_stabilizer/catalogue
python3 -B "$p/join.py" "$archive"
~~~

Use `--ldc` to name a different Collider checkout. Only `--write` replaces the receipt.
