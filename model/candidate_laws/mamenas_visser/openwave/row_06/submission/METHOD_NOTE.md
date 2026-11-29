# OW-06 · Spinor boundary on the charged exterior

\[
P_2^{(j)}=(I+F_j)/2-|\Omega_j\rangle\langle\Omega_j|,\quad
|\Omega\rangle=3^{-1/2}\sum_{i=1}^3|ii\rangle,\qquad
G=\bigcap_{j=0}^{2}\ker P_2^{(j)} .
\]

**Scope**: Four physical first-triplet stocks on consecutive addresses (1,7,10,11) of the nominated charged tag's exterior; retained same-sector crossings with the registered \(Q_p=0\) seam turns. Each run records agreed signs, tag delivery, verification or its complement. A second apparatus prepares and checks the spin-two-free four-site subspace. All count banks are simulated.

## Source and observable

The tag is selected from the existing charged-family daughter records, at 64 accepted ticks (163 and 131 opportunities in the two labs). Its admitted probability is 0.9999978350292427. The inherited calibrated frame aligns its circular polarization with the hub axis. A hub contact donates it to the first exterior site with probability 1/2 conditional on admission; the other three physical spins start in the axial host. We keep tag refusals and failures to donate. The four consecutive sites lie on the five-site ring. The experiment uses the three bonds between them. An observer can measure a bond’s spin-two flag by resolving the symmetric traceless tensor of two physical rotations. Its projector also equals \(C(C-2I)/24\), \(C=\sum_i(S_i\otimes I+I\otimes S_i)^2\) in the material spin-one unit. This identity is checked against the independent axis matrices. [Charged-source alignment](../coherent_ring/measure.py) · [Bond angular instrument and test](../boundary_doublet/test_domain.py)

One alternative to an integer-spin shell is fractional angular momentum carried at an open spin-one boundary. The AKLT spin-one chain supplies a precise version of this hypothesis. A related Interval Echo calculation motivates the construction only. The domain, contact instrument and probabilities below are computed on Mamenas–Visser. [Affleck, Kennedy, Lieb and Tasaki](https://doi.org/10.1103/PhysRevLett.59.799)

## Measurement that tests every prior boundary state

Prepare and verify \(G\), the common spin-two-free domain, on an independent cohort. Prepare a physical spin basis using
\[
g_M(i,j,k,l)=\tfrac12\operatorname{tr}(M\sigma_i\sigma_j\sigma_k\sigma_l),
\qquad M=I,X,Y,Z.
\]
These are four orthogonal vectors with squared norms 21,20,20,20. Each satisfies all three constraints. Stacking their matrices \(6P_2\) gives rank at least 77 over the rationals by elimination modulo 101. The four independent nullvectors give rank at most 77. Thus the dimension of \(G\) is exactly four, even over the complex amplitudes. The \(I\) and \((X,Y,Z)\) labels respectively transform as a scalar and a vector under global proper rotations. The Pauli boundary labels offer a possible pair of edge spinors; their whole action has ordinary integer spin.

Select independently one of four ordered adjoining bond pairs \((e,f)=(0,1),(1,0),(1,2),(2,1)\). A native SWAP **plus** on bond \(e\) gives \(P_+^{(e)}=(I+F_e)/2\), followed by zero contrast whatever the two fresh self-comparison bits. On adjacent bond \(f\), ask whether its physical angular detector measures spin two. For each of the four pair choices, the model probability of that joint public record is the expectation of
\[
G P_+^{(e)} P_2^{(f)} P_+^{(e)} G
=\mathrm{diag}(5/21,1/6,1/6,1/6)
\]
on normalized \(g_M\). The right side is the restricted effect; the same symbol \(G\) in the product denotes the projector. [Offline integer calculation](headline.py) constructs the four normalized diagonal entries from integer vectors, proves all off-diagonal inner products zero, verifies the kernel rank and recomputes the counts. **spin_two**, **physical_domain** and **exact_witness** give the separate full-tensor implementation. [Physical model calculation](../boundary_doublet/measure.py)

Every possible initial preparation in \(G\), including mixtures and coherent superpositions, therefore has at least probability \(1/6\) of exhibiting a spin-two violation in two recorded steps. The inequality is about protection of this particular proposed four-site domain under this retained-contact instrument. A different endpoint instrument, an emergent limit, or a different preparation calls for its own measurement. The changed first contact resolves \(P_2^{(e)}\) against \(I-P_2^{(e)}\). It preserves every state in \(G\) and the adjacent violation then has exactly zero probability. This control supplies angular-resolving protection.

## Does ordinary service produce the domain on the charged source?

On the donated charged start, offer bonds in order 0,1,2,2,1,0. Every nonzero grouped path is kept. A crossed plus gives P and has no turn. A crossed minus gives H if both independent self comparisons are minus; otherwise it gives T with the registered active \(\sqrt 2\) turn applied to both ends. For these retained cohorts, each fresh self comparison is made on separately replayed copies of the endpoint conditional on the same previous record. Thus conditional self-plus is \((1+\mathrm{tr}\rho_i^2)/2\), and the two self words can be marginalized precisely as stated. The input table gives both self-plus probabilities at every reachable prefix, so their individual probabilities can be recovered. No angular-domain feedback acts during these six bookings. Measure \(G\) and its complement by terminal projective verification, a supplied joint measurement. The \(10^{-13}\) cutoff for negligible child branches is bounded on the six-step tree by \(2\times10^{-12}\) in exact arithmetic, apart from rounding. Total mass is checked to \(10^{-12}\). [Complete prefix/termination records](inputs.json) · [Design](../boundary_doublet/DESIGN.md)

| Condition | Model probability |
| --- | ---: |
| Charged start verifies \(G\) | 0.050000000000 |
| Same source after six native contact offers, averaged over all 81 resolved words | 0.050844968963 |
| Largest conditional verification probability among words | 0.255401608466 |
| Native plus followed by adjacent spin two, prior \(G\) state | ≥1/6; scalar 5/21 |
| Angular-resolving changed law on the same prior \(G\) state | 0 |

The two labs simulate \(2^{21}\) launches per bank. The complete release histogram includes source refused, hub retained and every terminal word versus inside/outside. In the separate prior-domain banks, each launch yields either the specified joint event or its complement. Lab A counts 499,560/2,097,152 on the scalar and 349,778, 348,992 and 350,118 events on the vector basis. Each basis value in both labs meets the common two-sided Hoeffding radius 0.001387175 at 99% simultaneous coverage (16 allowed comparisons). The lower bound for arbitrary inputs is an exact finite consequence; it does not rely on simulated agreement. Earlier physical rotations of the complete coherently populated exterior gave zero half-integer bins in 83,881,195 admitted trials. A five-*copy* cyclic fringe of −1/32 and the supplied half-shift rotor control both resolve. [Prior source-matched observations](../coherent_ring/README.md)

| Choice | Why this choice was available | Consequence |
| --- | --- | --- |
| Daughter-selected tag, clock stops, ring addresses and aligned preparation | From prior charged-exterior study | A lab-prepared charged family tag; electron identity and field character remain open. |
| Four-site open boundary, spin-two-free constraints, Pauli templates | Motivated by the known AKLT half-spin hypothesis | Protection would need to come from native repairs. The joint verification and prior-domain sources are supplied calibrations. |
| Six scheduled bonds, one-step angular leak on each adjacent pair | Chosen to test this hypothesis after the catalogue was known | Scope is explicit; the exact leak bound covers every state in \(G\) for any of the four adjacent settings. |
| Physical angular units and local endpoint detector | The ordinary material rotation defines the internal integer angular unit | An independent electromagnetic angular-momentum coupling and an endpoint carrying \(J=\hbar/2\) remain open. |

**Decision.** The finite theorem discharges the question of whether this proposed four-site code is preserved. Establishing the official row would require an independently identified electron source and records of a half unit carried by its actual field. Neither storing two virtual boundary indices nor calibrating an external spinor supplies that implication. [Official clauses and decision](CLAUSES.md)
