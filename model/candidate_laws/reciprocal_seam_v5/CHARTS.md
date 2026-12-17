# Do the booked turns give all proper cell rotations?

[Specification](SPEC.md#booked-service) · [Calculation](charts.py) · [Independent checks](test_charts.py) · [Port words](base/tables/atomic-rechart.json) · [Detector tables](base/make_tables.py)

**Yes, on the five-level code of a booked stock.** A holder can book a word of two-pulse turns for each of the 60 proper rotations of its cell. Each rotation has two distinct lifts among these words. The twelve booked currents that carry out the rotations also let a second holder verify the relabelling.

## What the observers compare

Freeze one single, its reference, the contact chart and one common setting across the input family. On matched copies apply the port turn Uₚ(θ) = exp(iθHₚ), where Hₚ = Pₚ − Qₚ uses the oriented triplet and doublet [projectors](base/cell.py) of the booked service. Compare the return against idle on each of the 24 analyzers. With a coherent reference, setting B gives plus probability

    1/2 + Im[conj(tr U) tr(B U)] / 25.

Subtracting the negative pulse from the positive pulse gives 2 sin(θ)(3 + 2 cos(θ)) tr(B Hₚ)/25. The finite pair at ±π/6 sees the same twelve directions as the slope. Removing the common port average leaves eleven. The observed contrast between two pulse orders vanishes on the six opposite-port pairs and changes on the other sixty.

For the **continuous booked menu** every generator is traceless, Hermitian and block diagonal on 3 ⊕ 2. The real dimension bound is 9 + 4 − 1 = 12. The exact rank of the twelve responses attains it. The trace metric is positive on this span. All 66 Hermitian commutators i[Hₚ,Hᵣ] belong to the same space and span eleven dimensions. The sum of the generators is diag(4,4,4,−6,−6). This gives the complete common current with Lie type su(3) ⊕ su(2) ⊕ u(1). Fixed-angle detector trials alone establish no continuous central control.

## How to change the chart

At port p apply +2π/5 and at the opposite port apply −2π/5. Exact multiplication over the sixtieth cyclotomic field checks the 144 primitive conjugations. For each of the twelve turns V this gives V Hₚ V† = Hᵣ for every p. The resulting permutations preserve the orientation of the cell's triangles. Compose these permutations in chronological order. Turns based at 2 and 6 suffice for all 60 rotations obtained independently from the oriented cell incidence.

Compile **both** [registered words](base/tables/atomic-rechart.json) per rotation. Exact products give 120 distinct matrices, closed under the two generating turns and containing every primitive turn. The longest of these words takes nine vertex turns. The two lifts of any one rotation differ by diag(1,1,1,−1,−1). A comparison within the doublet alone loses this relative sign. A coherent comparison spanning triplet and doublet can resolve it, given the required charge reference. Four of the 120 matrices commute with the fixed electric charge axis.

The [detector table](base/tables/table-contract.json) has **120 slots but 87 distinct lifts**. For each rotation it uses a shortest supplied word and its inverse. They need not be the two lifts of that rotation. The replay checks 904,320 ideal probabilities across these slots, 157 pulse choices, 24 analyzers and the raw and corrected arms. Every corrected coherent panel has rank twelve. These are calculations on the booked code. A detector slot does not show that observers completed an unbooked route.

## What the electric record changes

If only the final net electric difference marks the comparison, ignoring it removes interference between unequal charges. The idle overlap of a final operator U then uses Uᵢⱼ only where qᵢ = qⱼ. The corrected arm has rank ten per slot. Combining fresh raw and corrected trials on the same input menu restores twelve on **114 slots**, gives eleven on slots 32, 33, 86 and 87, and ten on 0 and 1. These zero-based slots follow the detector order. Extra marks at intermediate times can change the answer. The [delivery readings](SPEC.md#release-and-detection) include the transfer probability and terminal charge accounting.

The proofs of completeness and inner action concern the declared local service. They do not establish completeness for extra independently addressable controls, generation of those turns by a contact that nobody books, or accepted transport around every overlap at a common observer. They do not identify a doublet sign with a measured spatial spin.

## Replay

Run from the repository root. The replay pins the SHA-256 of the port words and of the uncompressed table. The rank and word checks use exact arithmetic. Detector comparisons use absolute tolerance 5 × 10⁻¹². Tests also form every lift from independent matrix exponentials and compare a missing-pulse control.

```sh
python -m model.candidate_laws.reciprocal_seam_v5.charts
python -m pytest -q model/candidate_laws/reciprocal_seam_v5/test_charts.py
```

The Python entry points are `booked_generators()`, `pulse(port, theta)`, `vertex(port)`, `lifts()` and `run()`. Each lift yields the port permutation, the chronological vertex word and its 5 × 5 matrix.
