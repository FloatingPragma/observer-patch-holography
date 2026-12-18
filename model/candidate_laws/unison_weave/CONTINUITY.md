# Which Weave transfer can account for a change of charge?

**1 · Repair, 2a · Source comparison and 2b · Shared records.** In each of eight Weave settlements, at least one home returns to the same load in one write while the signed impulses at its three contacts sum to a nonzero number. This rules out interpreting those impulses, with any common nonzero gain, as the complete conserved current of a charge determined by the home's load alone. The ordinary transfers give exact local balance. A driven scalar can still respond to the signed impulses. The identity of the physical electric charge and the final OPH law remain open.

[Reader](continuity.py) · [All eight witnesses](continuity.json) · [Controls](test_continuity.py) · [Drive comparison](field.py) · [Shared histories](CONSENSUS.md)

## One decisive write

At L1-7302, receivers 0 and 79 agree on home 19's first active write. Read the three contacts in its appointment order. The sign on a transfer is the gaining home's sign at the end of those contacts, before the rate reading, as specified by [Weave](law.py).

| Peer | Home 19 load | Ordinary gain | Gaining home | Its sign | Marked gain at 19 |
|---:|---:|---:|---:|---:|---:|
| 17 | 1 → 1 | 0 | — | — | 0 |
| 16 | 1 → 0 | −1 | 16 | −1 | +1 |
| 18 | 0 → 1 | +1 | 19 | +1 | +1 |

For **any** time-independent assignment \(Q_{19}(\ell)\) to local load \(\ell\), the change is \(Q_{19}(1)-Q_{19}(1)=0\). The proposed signed inflow with gain \(k\) is \(2k\). No \(k\ne0\) works, even if different homes use different charge tables. Reversing the common orientation cannot help. The two contacts could move stocks with different charges at equal load. That interpretation would require a further observable distinguishing them.

## The exact constraint

[Machine 7](https://learn.floatingpragma.ai/book/machine/chapter/7) distinguishes the finite gauge-register example from a direct write. [Machine 8, step 3](https://learn.floatingpragma.ai/book/machine/chapter/8) ties the Reciprocal Seam write to the **change of stock charge**. That is a specific law and dictionary. We test the analogous accounting question on Weave's home graph, with no imported stock charges. [Outputs 22](https://learn.floatingpragma.ai/book/outputs/chapter/22) concerns the local current algebra. [Outputs 21](https://learn.floatingpragma.ai/book/outputs/chapter/21) also needs a rule for transporting a frame and a field step that preserves Gauss balance. The [three OPH premises](../../../docs/BASIS.md#the-three-premises) do not identify the scalar drive with an electric current.

Take one integrated number \(f_e\) per home contact, positive for a gain at the lower-numbered home. Write \(D_{ie}=+1\) at this home and \(-1\) at the other. The ordinary \(f_e\) comes from the two mirrored comparison codes. The proposed marked value is \(m_e=f_e s_{\rm gain}\), before the scalar meter's corner weights. These are readings on the graph of **homes**. The meter applies a separate difference operator on **corners**. A home charge prediction needs a correspondence such as the one tested here.

For a conserved source without an extra reservoir, require
\[
 R_t=\rho_{t+1}-\rho_t-Dm_t=0.
\]
The index \(t\) counts completed active writes from each origin's opening, with contacts matched as in the two deliveries. No duration in seconds is used. Summing over a region leaves just its boundary transfers, since internal endpoints cancel. All singleton equations imply every such cut equation. Global cancellation alone is much weaker.

There is also an exact implication for the Abelian source coupling. On the internal twelve-port graph Lean proves [sourcePairing_gauge_invariant_iff](../../../Lean/Geometry/PortChargeMinimalCoupling.lean#L470). Here is the argument for the different graph used in this test. Put \(\partial=-D\) and \(hJ_t=m_t\), \(h\ne0\). For \(T\) writes use the pairing
\[
 S=\sum_{t=0}^{T-1}\{\langle m_t,A_{t+1}\rangle+
 h\langle \rho_t,\phi_t\rangle\}.
\]
Under \(A_t\mapsto A_t+\partial^T\chi_t\) and
\(\phi_t\mapsto\phi_t-(\chi_{t+1}-\chi_t)/h\), with \(\chi_0=\chi_T=0\), summation by parts gives
\[
 \Delta S=\sum_{t=0}^{T-2}\langle\chi_{t+1},R_t\rangle.
\]
Thus invariance for all such changes is equivalent to continuity at every **interior** transition. The last transition is unchecked by this particular variation. A unit change of frame at home 19 just after write 1 gives \(\Delta S=-2\) for the signed proposal at unit gain. The test recomputes this directly in the two-write pairing. This is a finite obstruction for the specified real linear coupling. It is independent of the normalization of \(h\). It does not cover a general non-Abelian transport equation.

## What the two receivers can check

For each [unlaunched settlement](manifest.json), [redeliver](../unison_dwell/read.py) the journal to homes 0 and 79 or 319 and require both original receipts. The manifest SHA-256 is
`f89c3996813c0d3283445af053bc11856ccbd0945da0d834d0077f4eb75dc678`.
Reconstruct gains and marks at both ends independently from the local tuples. Match each pair by its shared corners and check against the [field reader](field.py). Use \(\rho_i=\ell_i-1\) at unit gain for the counts.

| Comparison | Interior only | Including last |
|---|---:|---:|
| Writes | 1,167 | 1,175 |
| Home and write pairs | 359,040 | 360,640 |
| Ordinary balance failures | 0 | 0 |
| Reversed ordinary balance failures | 9,855 | 9,925 |
| Signed balance failures | 8,162 | 8,224 |
| Unchanged load with nonzero signed inflow | 1,429 | 1,443 |
| Writes with at least one signed failure | 1,080 | 1,088 |
| Failures of the whole-sphere signed sum | 0 | 0 |

These are exact integer comparisons on the archive. They require no independence assumption or fitted gain. For ordinary transfers \(D f_t=\ell_{t+1}-\ell_t\) follows for every legal history by telescoping the three local changes. Summing ordinary transfers from opening therefore reports **changes** of regional load. An absolute Gauss law \(DE=\ell-1\) on a closed graph would also require a neutral opening. Seven of these eight openings fail that total. Even on the neutral opening a consistent initial field would have to be identified. Assigning a compensating background would be an extra premise.

## Consequence for the design

If the charge change is fixed, a different current can give the same readings on every cut exactly when its difference from the first lies in \(\ker D\). On a single edge or a forest there is no nonzero such correction, by removing leaves. A repair that changes only one seam must write exactly the measured endpoint charge gain in that convention. On a closed ring an oriented circulation is allowed. The [control](test_continuity.py) adds a unit circulation on the five homes around corner 0 and preserves every balance. Deleting one edge produces two failures.

[Regional continuity](../../../Lean/Screen/RegionalContinuity.lean#L86) and [discrete Gauss solvability](../../../Lean/Screen/DiscreteGauss.lean#L24) formalize the corresponding incidence statements for the **internal cell**, with \(30-12+1=19\) independent circulations over the rationals. For a connected sphere of \(N\) three-neighbour homes, a spanning tree instead gives \(3N/2-N+1=N/2+1\). Deciding how the circulation evolves needs an independent reading on loops. Balance by itself fixes neither that evolution nor the charge unit.

Further possibilities include an independently measured change in another local charge register, a compensating current, or the separate scalar response already tested on these tapes. Defining a new register by accumulating the signed drive makes its balance automatic and provides no independent test. To identify a source, compare its independently read changes against withheld cut transfers on the same preparations, including returns to equal load such as the one above.

~~~sh
python -m model.candidate_laws.unison_weave.continuity
python -m pytest -q model/candidate_laws/unison_weave/test_continuity.py
~~~
