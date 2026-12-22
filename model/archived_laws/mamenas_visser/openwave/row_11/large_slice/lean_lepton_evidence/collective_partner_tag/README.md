# A joint marked label on the next shared turn

**Archive.** This comparison reuses the 1,498 receiver appointments and charge orders from the [marked partner clock replay](../marked_tag_transport/README.md). The center's and receivers' archived click words are checked against their ordinary records. The repeat instrument keeps the previously enrolled transfer and freezes the booked turns. At the first later service with an independently marked spectator on that local pass, the reader compares the two marked stocks. The receiver, former partner and spectator ports are `(0,1,5)`, `(2,3,4)` and `(2,11,4)`. The reader's projections and the retained transfer are supplied interventions on those bookings.

**Measured premise.** On a charged arrival the joint reader projects the two occupied triplets onto the trace, antisymmetric and symmetric traceless parts of their coefficient matrix. It records the same label after each common booked turn, with zero mismatches in both repeat banks and a simultaneous upper allowance of 0.029%. The first later service touches only one of the two ports and gives 2.03% to 3.08% mismatches across the directions. All charges in the alternate order are kept in both banks. At unchanged arrival, rotating just the spectator by a fixed cyclic basis change shifts the trace frequency in all three directions beyond the bank's simultaneous bounds.

**Finite implication.** The real common action sends the coefficient matrix \(X\) to \(R X R^T\). The [Lean comparison](CollectivePartnerTag.lean) establishes the preservation of trace and identity and the equivariance of transposition under this action. The three orthogonal projections are linear combinations of these operations. It follows that **the joint tag is precisely conserved during the common turn**. The measured single-port and spectator controls limit this interpretation to the pair and the shared interval. A native current that selects a transportable charged species remains open.

The [receipt](receipt.json) holds both independently seeded repeat banks, the other charge order, and the word chain from transfer through the common and first unshared services. The sampling bounds use a single two-sided 99% Hoeffding budget across the reported comparisons. Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 python -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.collective_partner_tag
```
