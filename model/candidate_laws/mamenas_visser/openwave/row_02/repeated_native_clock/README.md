# Repeating the native handoff and reading its clock

On both My Passport releases, the unchanged reverse booking reveals which lane carries the mark. A vacant lane repeats its last sign while the occupied lane flips with probability one half. A clear-only phase adjustment restores the shared sign law on the selected tape and allows two complete returns with the same material and clear registers. The selected active tape advances a local orbital clock by **1.13373 radians per period**. The matched complex clock reading agrees across all three input phase settings. [Design](DESIGN.md) · [Complete detector records](records.json.gz) · [Independent decoder](verify.py)

The two sources are the same level-12 and level-13 optical releases with all 46 earlier gateway histories and both launch phases. The same two disjoint paths on each release are followed outward and backward without changing the occupied lane. Each attempted native exchange records both signs. A mismatch with the scheduled pair or a collective layer stay stops the run, and every stop stays in its original denominator. The clear stocks are commissioned once, then kept through both returns. The feedback rotates only their clear blocks based on prior public signs. The active mark undergoes the actual native turns, with the inverse reserved for the independent parked clock reference. [Ranged paths and initial shared tape](../parallel_native_band/README.md) · [Native full-register cycle](cycle.py)

| Observer comparison | Result |
| --- | --- |
| Unchanged first reverse booking, after two active outward moves | Vacant lane never flips. Occupied lane flip frequency in [0.49998, 0.50002]. |
| Calibrated empty-pair SWAP mean after each clear plate | Absolute bound below $5.58\times10^{-7}$. |
| Selected return rate, per gateway arrival | [0.000244105, 0.000244176] after one period, [$5.9068\times10^{-8}$, $6.0137\times10^{-8}$] after two. |
| Independent Cartesian active-period angle | [1.1337290, 1.1337305] radians, enclosing all four lanes and both stations. |
| Selected circular lines at one and two periods | Both quadratures agree with the independent one-period forecast and its square. Largest phase point error 0.01740 radians. |
| Active versus parked full held clock | At least one quadrature differs by more than 0.28776 on both releases. |
| Difference between matched complex clock returns at even, odd and quarter-turn inputs | Simultaneous upper bound below 0.02094 across both tapes and all stops. |

The terminal spatial reader compares the full retained records with the branch frames carried through the scheduled turns. Its largest point drift from the corresponding input quadrature is **0.00340**. The fixed-laboratory clock receiver reads the uncorrected marked rotation, with the same tape and clear witnesses on both reference arms. Separate line banks keep the rejected line weight. The estimates use a simultaneous 99% counting family. Each station draws $2^{48}$ simulated original starts per bank to resolve the rare eight-stroke return. [Acquisition and stopping records](measure.py) · [Count reconstruction](verify.py)

## What follows from the records

Without the return plate, the actual old empty-pair branch is a SWAP eigenstate. A common endpoint turn commutes with that exchange, so the next sign repeats exactly. In the occupied lane the collective destination record committed a mark and clear order, giving orthogonal original and exchanged arrangements on the next booking. Both signs then have half weight. With the supplied clear-sector compensation, the empty branch keeps exactly the six possible orderings of three orthogonal clear directions. The average exchange mean over the eight local sign plates is zero. A calibrated phase between two plates with bracketing signs sets the vacant mean to zero. The independent empty-pair sign counts test that premise at every stage. The two matching signs followed by a collective move then have weight $1/8$ at each reached stroke, independent of the input mark in the coherent span. This gives both return rates. [Finite reverse-sign identity](RepeatedClock.lean) · [Full native tensor and balancing checks](cycle.py)

On a completed tape, the return sends lane A to A and lane B to B. For equal-weight preparations the matched complex return is $(a+b)/2$, where $a,b$ are the separately referenced orbital returns. The opposite-Fourier receiver reads $(a-b)/2$. Both formulas are independent of the input relative phase. Each independently resolved circular line has the finite recurrence $z_2z_0=z_1^2$ for a common period. The measured phase advance and recurrence therefore establish a tape-conditioned orbital clock. They establish a phase-flat matched return for this retraced aperture even though the local orbitals advance. [Finite complex return and recurrence](RepeatedClock.lean)

This return discharges the repeatability premise for the declared selected branch. It supplies no pair of independently calibrated longitudinal momenta with different free-clock advances. A separate native countershift has a measured dispersive phase shell on its supplied cyclic guide. The remaining comparison is an optical impulse and free-energy ledger on that same cyclic band. **OW-02 remains Partial.** [Measured cyclic shell](../gateway_cyclic_clock/README.md) · [Optical recoil standard](../gateway_optical/README.md)

Replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.repeated_native_clock.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.repeated_native_clock.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/repeated_native_clock/RepeatedClock.lean)
~~~
