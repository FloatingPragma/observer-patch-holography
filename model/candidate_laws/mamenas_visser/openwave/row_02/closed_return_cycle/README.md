# Work across the preparation and return cut

The split returns 185/11 and 185/10 feed the archived singleton addresses 185/1 and 1642/1 along disjoint routes of 2 and 233 contacts. Both observers compare blank, A, B and AB against the same loaded return stock. Every sharp placement follows a retained comparison. The receipts keep both signs and all stays, advances and exhausted deadlines. A rejected preparation runs the reverse schedule from its recorded stopping address. A separately charged supplied exchange returns the marks whose reverse deadlines expire. The terminal sector records then agree with the reference on all starts. [Frozen design](DESIGN.md) · [Split-return qualification](../native_split_return/README.md)

The two stations independently compare supplied work meters before and after the held cut. Let (M) be the reversible material holding, (F) the electrical holding, and (C_f,C_r) the charges of opening and completing the apparatus, including offers that refuse and supplied exchanges. The signed work reads (M+F+C_f) to the cut and (C_r-M-F) from the cut. Their sum is (C_f+C_r) for every completed restoration, including preparations that never arrived. When the apparatus has no operating charge, the prescribed signed cycle is exactly zero. When it has a charge, the net compares operating costs across the four lots. Independently reading the signed work, operating store and electrical holding at the cut retains the reversible material increment. [Finite identities and error bounds](ClosedReturnCycle.lean)

The supplied electric register verifies the signed midpoint work on each accepted route edge against the difference in electrical holdings, including each possible stop and reverse prefix. A switched triangle adds (3/32) chart work units only when both requested arrivals have happened. The triangle has zero vertex divergence. A separately supplied (1/8)-unit reversible pair store shares that electric reading and the complete transport tape. It shifts both the forward holding and the refund by the same amount. The full-cycle register therefore admits either value. The cut comparisons identify the supplied increment independently of the electric reading.

Each lot starts with 32,768 trials per station. The pair arrives in 30,939 and 30,951 trials. The other 1,829 and 1,817 pair starts retain forward refusal and restoration records. The supplied final exchange is used in 1,751 and 1,700 pair trials, counting use after both arrivals and refusals.

| Connected work comparison in chart units | Station A | Station B | Simultaneous 99% counting radius |
| --- | ---: | ---: | ---: |
| Electrical holding with the gradient | 0.116588 | 0.116593 | 0.000699 |
| Electrical holding with the triangle | 0.210447 | 0.210365 | 0.000699 |
| Material holding from the forward cut with the triangle | 0.000048 | 0.000047 | 0.001420 |
| Material holding from the forward cut with the pair store | 0.125019 | 0.125035 | 0.001420 |
| Material holding from returned work with the pair store | 0.125064 | 0.124959 | 0.001398 |
| Material holding from signed reverse work with the pair store | 0.125091 | 0.124955 | 0.001442 |
| Net cycle with the triangle, all starts | −0.000336 | −0.000846 | 0.000022 |
| Net cycle with the pair store, all starts | −0.000339 | −0.000843 | 0.000022 |

The material and electrical entries compare resolved preparations. The all-start net includes both directions of every refused start and every supplied final exchange. Its observed contrast can be nonzero because the stations book different accrued operating charges. Its invariance under adding a reversible pair term holds exactly on each transport tape, without a counting or small-offset assumption.

The archive authenticates the source and route addresses. The native retained comparison supplies the sign and sector-disposition law. The seeded instruments supply the held material and electrical terms, the opening and offer costs, the forced exchange and the return reset. Sector restoration asserts the measured address and occupation ledger. A physical rest-work claim requires the same signed cut and refund comparison on a freely returned source, with its signed native field and complete operating terms independently measured. A net-cycle null alone leaves the reversible pair term undetermined.

## Replay

With the formation experiment's Python dependencies installed, run this from the repository root.

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.closed_return_cycle
```

Add `--archive PATH` to verify the sparse source and gateway rows against the formation disk. The [receipt](records.json.gz) includes coupled counts of the two stopping positions, total forward and reverse offers, supplied reverse hops and multiplicity. Each independent seeded work bank reads the indicated resolved, refused or all-start cohort. Verify the exact cut and cancellation statements from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/closed_return_cycle/ClosedReturnCycle.lean
```
