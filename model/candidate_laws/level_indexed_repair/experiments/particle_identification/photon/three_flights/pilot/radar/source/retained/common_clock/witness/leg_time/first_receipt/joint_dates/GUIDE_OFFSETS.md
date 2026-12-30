# Can guide observers carry one phase calibration between launches?

**Two guides exclude one constant relay wait together with repeatable pilot offsets and an equal transit time on the same bond.** Observer A (1940) counts incoming payments from 1943. Observer B (2035) counts incoming payments from 2038. These payers stay the same and each pays its observer 36 times in each exposure. Let Δ be the date of B’s nth receipt minus the date of A’s nth receipt, in a proposed reconstruction giving both pilots a common period. A transferable offset requires the same Δ on both campaigns, with the receipts numbered from their enrollment. Each launch can have its own time origin. [Payment and work reader](guide_offsets.py)

| Guide | A’s local comparison | B’s local comparison | Interval fixed by both reports |
|---|---|---|---|
| Negative 4/1/1603 | Issues to B at entry 5, before mark 4 | Receives at entry 4, issues onward at entry 6, after mark 4 | A's issue to B's first onward issue takes **more than Δ** |
| Negative 4/2/189 | Receives at entry 4, after mark 3, then issues to B at entry 5 | Receives from A at entry 3, before mark 3 | A's receipt to B's receipt takes **less than Δ** |

The first interval consists of the A→B flight and the wait at B. The second consists of the wait at A and the A→B flight. Each wait ends at the receiving observer's first subsequent issue. The 96-grant work purchases return exactly **95/144** for the squared length of the directed bond in both runs. Consequently any common conversion from this length to an exact transit duration makes B’s wait on the first run **strictly longer** than A’s wait on the second if the offsets transfer. The four bracketing readings resolve the sign of this difference. They supply no minimum time gap. With transit durations τ₁ and τ₂ allowed to differ, the necessary relation is w₁ − w₂ > τ₂ − τ₁. A common mean over several waits can accommodate these inequalities.

An independent pair illustrates the size of the phase discrepancy for the trial transit conversion 1/200, guide period 1/2 and relay wait 1/4 in the chosen time unit. Comparing 1659's receipts from 1642 with 1940's receipts from 1943 gives a required phase difference **above 0.14246** on positive 4/3/189 and **below 0.101615** on positive 2/3/1603. Subtraction removes each launch’s arbitrary origin. The negative pair above removes dependence on these three trial numbers.

The conclusion tests repeating each numbered pilot campaign and transferring its phase. If each receiver can reset its own origin between runs, the shared Δ needs an independent measurement. Run `python3 -IBS guide_offsets.py` next to [the guide reader](guide.py).
