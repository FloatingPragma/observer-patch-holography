# Can a spherical preparation produce a nucleon-like face?

Two simulated laboratories can distinguish a supplied antisymmetric triple from the product material on the Mamenas-Visser sphere. On two faces of level-13 cell 0, the upper bound on determinant fidelity was **0.003541** across the product-source assays. On the same one- and two-mark faces with a supplied determinant, the lower bound was **0.996831**. Replacing one port of the determinant with an independent triplet reduced its exact fidelity to **$1/9$**. The entire subsequent distribution of local maintenance bookings was the same as for the intact determinant. [Both readers, bookings and control counts](records.json) · [Design and thresholds](DESIGN.md)

## The sphere measurements and the face assay

The archived screen has 1,342,177,280 cells. The selection rule uses the first cell with a face of each requested occupation, then the first such face in port order. It uses only the sector readings. The selected cell is 0. Its archived polarization detectors compare each single port with its initial polarization. Its 25 original bytes, gateway addresses and peer sector labels allow an offline replay of both sweeps at that cell. [Archive excerpt](archive_cell.json) · [Spherical formation protocol](../../mamenas_visser_formation/README.md)

| Level-13 face | Sector readings in listed port order | Archived nonzero-contrast bookings incident to the face | Both original readers clicked after the first internal pass |
| --- | --- | --- | --- |
| Ports $(0,1,5)$ | `010` | 4/16 in the first sweep, 4/16 in the second | Port 0 |
| Ports $(0,10,11)$ | `011` | 2/16 in the first sweep, 3/16 in the second | Port 0 |

The shared port counts once on each of the two overlapping faces. All 84 cell and gateway bookings come from that cell's archive. The fresh assay repeats the sphere's sector-heralded product supply on those histories and adds local three-colour detectors. Each lab sets its terminal axes from the public bookings and compares trial-matched tags across the three ports. The extra colour detectors are a bounded simulation on those recorded histories. The original spherical archive contains no joint colour readout. [Extraction and address rule](sphere.py) · [Acquisition and blind readout](measure.py)

Separate control preparations hold the archived word and contact order fixed, and renew the three independent SWAP banks at each visit. All twelve cell marginals and the three enrolled remote marginals are uniform in their recorded triplet. One arm supplies a determinant, one supplies the corresponding classical mixture of six colour permutations, and another supplies independent mixed ports. A fourth arm replaces one port of the determinant by a fresh uniform triplet halfway through the two sweeps. The nonadjacent arm places the supplied determinant across three sites with no internal seam between any two. The open local control has three fixed, uniform peer marginals.

| Source in the new assay | Exact determinant fidelity in the transported frame | Envelope of lab B's simultaneous intervals, across both material words and cuts |
| --- | ---: | ---: |
| Sphere's product of aligned triplets on its recorded bookings | $0$ | $[0,0.003541]$ |
| Independent uniform triplets | $1/27$ | $[0.033318,0.040553]$ |
| Classical mixture of six colour permutations | $1/6$ | $[0.161957,0.171056]$ |
| Supplied antisymmetric determinant on a face | $1$ | $[0.996831,1]$ |
| Its first port replaced at cut one, followed by a further full sweep | $1/9$ | $[0.106873,0.115104]$ |
| Supplied determinant on three mutually nonadjacent sites | $1$ | $[0.996831,1]$ |

Lab A's four-basis coincidence test gave a lower bound of **0.962943** on the intact and separated determinants. After erasure its intervals included $1/3$ at both cuts on both faces. Lab B resolved this case with its additional settings. Every reported interval has simultaneous coverage of at least 99% over both labs and all 24 terminal panels under the sampling design. Each setting has 65,536 simulated draws from its joint detector law. The receipt retains all 27 ordered outcomes, including complements, and the anonymous lots and source key. [Raw counts and decoded intervals](records.json)

## What the maintenance records distinguish

An active booking means that the recorded contrast $s$ is nonzero. On the primary one-shot sphere, $s=0$ or $\sqrt2$. The squared settings sum to twice the active count. The controls also record whether the specified rotation is nonidentity, since a gateway can receive a nonzero setting and have vanishing generator. On the controlled one-mark face the observers booked 6 and 7 active contacts across the two sweeps, with 5 and 4 actual nonidentity turns. On the two-mark face they booked 9 and 1, all giving nonidentity turns. Each face had 16 incident bookings per sweep. The record distinguishes these workloads.

At any booked contact of the matched controls, write the three independent SWAP signs as $a,b,c$ for $aa,bb,ab$. The setting is positive if $c=-1$ and at least one of $a,b$ is positive. Each local marginal has purity $1/3$, so $\Pr(a=+)=\Pr(b=+)=2/3$. The cross-stock overlap is $1/3$ in equal sectors and zero in opposite sectors. The exact active probabilities are **$8/27$ in equal sectors and $4/9$ in opposite sectors**. The one-mark face consequently has expected count $160/27$ per sweep and the two-mark face $152/27$, using their observed same- and opposite-sector contact counts.

The independent-stock controller sees only these marginals. It therefore gives **identical laws for every booking transcript** of the intact, damaged, classically correlated and mixed-product controls on a given face. Coupling the draws makes this equality visible record by record. Comparing two ports of a single entangled triple by a quantum SWAP would be a different measurement. Binding energy needs an independently calibrated release, separation or capture measurement on that triple. These workload counts cannot tell whether erasing a constituent destroyed the joint correlation, and carry no measured value in energy units.

## Which finite implications apply to the sphere?

The spherical source starts every port independently in $(|0,x\rangle+|1,x\rangle)/\sqrt2$. The initial six seams commit local sector tags; the copies used to set later contrasts are independent of the delivered register. Conditional on a complete public history, including any monitored branch, every operation on the delivered ports is a tensor product of one-port Kraus operators. On a product input its unnormalized output factors. Normalizing a positive branch preserves this factorization. Dropping some public outcomes forms a convex mixture of products. Thus throughout the native finite sphere experiment the product source gives fully separable face preparations, including under classical feedback and selection by recorded sector word. This reasoning also preserves separability across a particular cut after a port is discarded and independently replaced. The Lean result proves the matrix factorization along every finite transcript. [Finite product-branch theorem](ProductBranch.lean) · [Source and booked instruments](../../mamenas_visser_formation/tables.py)

Let $A$ project onto the normalized three-triplet determinant. For normalized pure product vectors $u,v,w$, its probability is $|\det[u,v,w]|^2/6\le1/6$ by Hadamard's inequality. Convexity gives the same bound on every fully separable source. Across each bipartition the determinant has three equal Schmidt weights, giving $\mathrm{tr}(A\rho)\le1/3$ for every biseparable source. These bounds hold in arbitrary local analysis frames. In the frame transported from the sphere's identical $x$ preparations, the three columns coincide and the exact fidelity is zero. Replacing one port in the supplied determinant yields $I/3\otimes P_{-}/3$ in that frame, where $P_{-}$ is the rank-three antisymmetric projector on the other two ports. Its overlap with the determinant is exactly $1/9$. The next sweep preserves this value. No subsequent classical booking can restore genuine tripartite entanglement across the erased cut.

Lab A uses the four qutrit bases' identity $\sum_m E_{ij,m}=I+S_{ij}$, where $E_{ij,m}$ asks if the two local tags agree and $S_{ij}$ swaps the internal labels. Thus $F_A\ge1-\sum_{ij,m}\Pr(\mathrm{equal}_{ij,m})/3$. Antisymmetry also places $F_A$ below the all-distinct probability in every common basis. Lab B estimates $F_A$ directly from all 64 setting triples using the dual of each rank-one outcome projector $P$, namely $P-I/4$. Its linear estimator weights each ordered outcome by $\mathrm{tr}[A\bigotimes_j(P_j-I/4)]$. Hoeffding bounds on the observed counts give both labs' intervals. [Four-basis identity](../../mamenas_visser_defect_catalogue/particle_search/ColourReadout.lean) · [Independent reconstruction checks](test_nucleons.py)

## Proton, neutron and conjugate readings

The one-mark face reads **0** above a one-mark material reference and **−1** against a two-mark reference. The two-mark face reads **+1** and **0** respectively. These permit a neutron or antiproton material reading on the first face, and a proton or antineutron reading on the second. Complex conjugation leaves the determinant density invariant. Neither the sector counts nor the measured entanglement settles the reference choice. Native service also preserves the recorded spatial support. The three separated ports `(0,2,9)` and `(0,2,8)` retain the supplied internal witness at the two occupations. These records establish protection of a prepared correlation and exclude its generation on the specified sphere source. A bound nucleon and its conjugate require additional discrimination by a binding or reaction measurement and an electric or baryon-sensitive readout on the same excitation. [Constituent and conjugate assignments](../../mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md)

## Replay

Run from the RER root. The receipt replay needs only the small included excerpt. Its source can also be checked at the mounted spherical archive with `python -m model.experiments.mamenas_visser_family_measurements.nucleons.sphere "/path/to/archive"`.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.experiments.mamenas_visser_family_measurements.nucleons.measure --check
OPENBLAS_NUM_THREADS=1 python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/nucleons
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/nucleons/ProductBranch.lean)
```
