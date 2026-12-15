# Five occupied holders on a path with three port directions

**152, 288, 291, 290 and 153 can all carry equal-charge colours on the same registered path.** After two continuing records, each block of four further records gives the colour action of two alternating matchings. The four contacts still occur one at a time. The signed port comparisons along this path span three directions.

The parallel study of the motion of one colour selected this path. The [independent check](test_five_chart.py) reads the [deposited wiring](../../../reciprocal_seam/runs/manifest.json) directly. It uses the [registered release](../../SPEC.md#which-clock-and-which-order) and the [booked port service](../../CHARTS.md). A trial with five colours puts one of the three colours on every holder. It uses a different preparation from sending one colour through four vacancies.

## 1 · Registration and the electric reports

Use Level 2, seed 2026120113, release `20261203-electric-seams-v1`. The level manifest SHA-256 is `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. The test verifies the deposited run index and the archive SHA-256 `81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb`. The archive supplies the two ends of every enrolled contact and their agreed priority. The preparations below are simulated follow-ups.

Number the five holders 0 to 4 in path order. These four edges form a complete component of the graph of bridges. Both holders of each edge received the other's first report. The indicated link readings are in thirds, with opposite signs at the opposite ends.

| Direction | Outgoing and incoming ports | Priority | Electric reading |
|---|---|---:|---:|
| 152 → 288 | 2, 1 | 25 | 1 |
| 288 → 291 | 2, 0 | 24 | 2 |
| 291 → 290 | 3, 10 | 23 | 3 |
| 290 → 153 | 1, 2 | 4 | 4 |

Each colour carries +1, a lower −3, an upper or vacancy 0. Hold the rest of the network fixed. Two ways to supply the exterior give the same internal colour experiment.

* **Small exterior.** Put lowers at 155 and 158 and a colour at 159. Set 153→155 to 3, 153→158 to 2 and 159→158 to 1. Leave all other exterior links zero and unspecified holders vacant. The total squared field is 44. The parked loop 153–155–154–157–159–158–153 has circulation 2. No free evolution of this exterior is assumed.
* **Gradient exterior.** Set potentials 14,13,11,8,4 on the path, 2 on 155, 1 on 158 and 302, −1 on 146,157,309 and zero elsewhere. Take each reading as the potential difference from sender to recipient. Place additional colours at 149,302,311,317 and lowers at 146,157,309. The remaining holders are vacant. Every enrolled loop now has zero circulation. The total squared field is 60.

The check sums all outgoing readings at every holder and compares them with its charge in each arrangement. The five active holders have fixed exterior contributions (0,0,0,0,5). Every colour exchange leaves all electric readings unchanged. The internal electric price is 30/108 per continuing count including waits. A separate comparison between the two preparations would have to account for their different parked contributions.

## 2a · A cut in the actual sequence

Suppress the common electric phase within one preparation. Let Tᵢⱼ = (I+i Sᵢⱼ)/(1+i), where S exchanges the two colours. The priorities give 34, 23, 12, 01 in chronological order. No pair of consecutive contacts in this first block can run together.

To reach a specified input just after 23, supply the inverse image under the first two visits. For vector x at that stop the input at release is F†x with F = exp(−2i·30/108) T₂₃ T₃₄. For a mixture use the same inverse on every component. This is a supplied preparation. The actual visits run forward.

The next four records are 12, 01, 34, 23. The middle two operations commute. At the second and sixth continuing records the full intervening action on the guide is therefore

    exp(−4i·30/108) B A,    A = T₃₄ T₁₂,    B = T₂₃ T₀₁.

The [native calculation](../../dynamics.py) checks the inverse preparation and this product on all 243 ordered colour words over all inventories. Starting from record zero and replacing the first four visits by the same product fails. The identity gives only the comparison at the indicated endpoints. In particular, a record or intervention between 01 and 34 can detect their ordering. A physical comparison at an intermediate stop needs its actual prefix.

## 2b · What the port chart constrains

Calibrate the positive colour projector Pₘ of each port m. On separate copies compare its pass probabilities at Pₚ and its complex conjugate in a shared real colour frame. Their difference Gₘₚ = tr(Pₘ(Pₚ−conj(Pₚ))) gives the Gram matrix of unit directions nₚ. The test independently checks G against four times the slow nonconstant projector of the twelve-port cell. Removing the imaginary part of every prepared projector erases the signed contrast.

Use half of the outgoing minus incoming signed comparison on each link. Put c = 1/√5 and a = (1+c)/2. The first three displacements have Gram matrix

    [1  a   0  ]
    [a  a   a/2]
    [0  a/2 a  ]

with determinant (1−c)/40 > 0. The fourth displacement reverses the first. Squared triangle areas on consecutive triples 012, 123 and 234 are 1/20, 3a²/16 and a/4 in this chart. The numerical checks use absolute tolerance 2×10⁻¹².

This establishes rank for the calibrated port contrasts with a supplied common frame. With all holders occupied, electric readings cannot distinguish their colour permutations. The [separate transmission experiment](five_arrival.md) tests orientation through all five occupied holders on the [ordered preparation](five_reference.md). An optical distance, proper volume and physical boundary response remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_five_chart"
~~~
