# Can one freely moving orbital stand for an owner's twelve ports?

Observers at addresses **1431127787**, **1431127789** and **1431127797** receive different outcomes after the same preparation reading at their common neighbour **1431127786**. Each source preparation contains one neutral upper weak stock and gives total home load one. Putting it at mouth 2, 8 or 0 predicts which neighbour receives it. At exposure four each matching receiver registers the stock on more than 80% of launches, with simultaneous 99% lower bounds above 80%. Two of the predicted receiver populations coincide exactly in a model that identifies all twelve source ports. The receiving owners distinguish them. [Complete terminal counts](port-transfer.json) · [Native forward calculation](port_transfer.py)

## Physical chart and preparation

The radius-two chart contains ten twelve-port owners. The [compact physical wiring](../row_12/submission_preparation/data/calibration-and-chart.json) authenticates thirty internal bonds per owner and nine distinct inter-owner gateways. On release `20261203-electric-seams-v1`, eight of those nine enrolled in both directions. The missing enrollment connects 1431127797/10 with 1431127799/8. Source 1431127786 enrolled all three of its mouths. Its rank-one comparison with 1431127797/3 was a strict birth. The neutral single used here is supplied on fresh replicas.

The manifest SHA-256 for the Level 202 radius-7,904 run is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Reacquisition reads the keys, core flags, contracted mouths, adjacency, reverse slots and material ranks from storage rows 6176699 through 6176723. Both ends of every internal gateway agree on the service and its rank. The compact projection includes the abstention. [Release manifest](../../runs/level202-r7904/manifest.json) · [Sharp archive schema](../../coupled/ELECTRIC_READERS.md)

Open the 300 internal bonds and eight mutually enrolled inter-owner bonds together. Hold the exterior shut. The time setting is the common seam exchange exposure, with unit coefficient on $(I-S)/2$ and coefficient eight on squared load difference. Every incident swap of the upper and a vacancy preserves zero current. There are no additional pulses or intermediate port measurements. Each fresh copy ends with a complete load read over all ten cells. The local port orbitals, simultaneous exposures and receiver clock belong to this free material comparison. [Physical chamber calibration](../../particles/standard_model/CONJUGATE_RELEASE.md) · [Release operator](../../electric.py)

| Port prepared at 1431127786 | Intended receiver | Matching counts at exposure 1 | Counts at exposure 4 |
|---|---:|---:|---:|
| 0 | 1431127797 | 29,097 | 106,342 |
| 2 | 1431127787 | 28,859 | 105,929 |
| 8 | 1431127789 | 28,990 | 106,017 |

Each entry uses 131,072 independent copies. At exposure one, either wrong neighbour has at most 21 arrivals in each of these banks. The interior port 1 gives 130,915 home readings at that exposure. In the equal superposition on the twelve source ports the home total is 127,208. The frozen experiment includes zero, one-quarter, one and four units of exposure, with every owner counted including the isolated owner. The simultaneous 99% probability radius over the 200 owner-bin comparisons is 0.006358, including rounding of the simulated counter. A direct spectral calculation reproduces the full terminal distributions. [Independent tests](test_port_transfer.py)

## An obstruction for every local orbital

Consider any candidate subspace spanned by one normalized orbital $u_i$ supported at each owner $i$. Across a single physical gateway between ports $p$ of $i$ and $q$ of $j$, the off-owner block is $-|j,q\rangle\langle i,p|/2$. When the amplitude on $p$ is nonzero, its entire first-order transfer arrives at $q$. Invariance of the candidate subspace would therefore require $u_j$ to be the sharp mouth $q$ up to phase. Different incoming neighbours use orthogonal ports. The sum of the probabilities $|\langle j,q|u_j\rangle|^2$ of retaining their sharp arrivals in the proposed orbital is at most one. For three equally weighted arrivals the mean complete retention cannot exceed one third.

Even a single active neighbour cannot give exact invariant one-orbital transport on this all-open chart. Within a twelve-port owner, acting on a sharp mouth gives coefficient $-1/2$ at each of its five internal neighbours. The component orthogonal to the required mouth has norm $\sqrt5/2$. Different owners have disjoint support, so leakage into these five ports cannot be removed by cancelling an amplitude on another owner when the launched orbital is the one at this mouth. This argument excludes exact invariant direct sums of one orbital per owner with any nonzero inter-owner hopping. It allows larger codes, controlled routes, approximate spectral reductions and preparations that have zero inter-owner hopping. [Local generator and chart](port_transfer.py) · [Three orthogonal incoming columns](test_port_transfer.py)

The uniform orbital provides a quantitative control. On an isolated owner the one-stock generator is $40I+L/2$, with $L$ the connected internal graph Laplacian. This selects the uniform orbital as a unique ground state independently of the transport test. Let $W$ insert this orbital at every owner and $H_{\rm cell}$ denote the one-stock contrast and odd-exchange sum on the graph of eight enrolled owner links. The exact compressed matrix is $W^*HW=40I+H_{\rm cell}/12$. Although rescaling the clock would reproduce these compressed hopping coefficients, it leaves leakage. For the source uniform orbital $w_0$, the release has $\|(I-WW^*)Hw_0\|^2=653/48$, the leading coefficient of its probability to leave the entire proposed code as exposure tends to zero. This verifies directly where the static owner model ceases to describe the physical mouths. A routed exchange tests a separate, controlled implementation of the owner graph. [Routed material comparison](ROUTED_MATTER.md)

Run the verifier from the repository root. The optional second command reacquires only the manifest and signed-address window used here.

```sh
python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_30.port_transfer --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_30.port_transfer --verify-archive
```
