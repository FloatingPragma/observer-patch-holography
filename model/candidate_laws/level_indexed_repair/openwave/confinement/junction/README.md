# Three sources with the same pair distances cost six or seven payments

On one whole Level 0 sphere, **every pair within either triple was four working contacts apart**. Observer 5 received three payments on its own clock in both trials. Bringing the sources (3, 7, 19) together required six transfers. Bringing (0, 2, 24) together required seven. These are the *smallest possible counts* for the measured boundary conditions, including routings the laboratory never tried. Once the three deposits reached 5, it could buy **three** new tasks in either trial. [Plan](PLAN.md) · [Payment books](books.json.gz) · [Checked readings](readings.json) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=junction-work)

### What the observers compared

Each of 38 working observers paid once through each door in a separate calibration. A working destination recorded the corresponding issue on its own receipt clock. The observers reconstructed 54 reciprocal working contacts and six outgoing collector contacts. Distances below count the least number of working contacts connecting two stations. Positions, elapsed times and distances in femtometres are separate measurements. In six independent one-grant trials the observers reached the other member of each pair in exactly four transfers.

For both three-source trials use one mounting. Each working station starts with one resident and its first door on a shortest measured route to 5. Only 5 waits. External grants of one at each enrolled source start the payments. Every other working station may serve until no such payment is affordable. At the third receipt 5 can issue three payments before it refuses a fourth. Both service orders and intake priorities gave the same costs. A second control allows each source exactly one payment. This costs three in both trials. The records identify three extra endpoints where work stopped, and 5 can now pay zero or one time. No tested transfer reaches a collector.

| Preparation | Least closed-boundary cost | Withdrawals at 5 | Withdrawals after stopping early |
|---|---:|---:|---:|
| 3, 7, 19 | 6 | 3 | 0 |
| 0, 2, 24 | 7 | 3 | 1 |

### Why fewer payments cannot do it

For each working contact subtract the number of reverse payments from the number of forward payments and reduce modulo three. At each station the divergence is issues minus receipts modulo three. A single payment contributes opposite residues to its two ends. The sum of divergences within an isolated component of nonzero contacts is therefore zero modulo three. A two-source boundary of +1 and −1 puts both terminals in the same component. Three +1 terminals also have to lie in a single component, since no proper nonempty subset sums to zero. All other divergences must vanish, including at 5 where three receipts give zero modulo three. An extra endpoint is visible in the early-stop control. An unmeasured open outlet could invalidate this inference.

Every nonzero contact costs at least one payment. Hence a pair costs at least its shortest distance. For three terminals A, B and C, a connecting subgraph contains a tree joining them. In this tree the three arms meet at a vertex j, possibly one of the terminals. Their total length is at least the minimum over working j of d(A,j)+d(B,j)+d(C,j). Conversely, joining shortest paths from a minimizing j gives a connected subgraph of at most that cost. The two bounds agree. This is the three-terminal Steiner tree cost on the measured graph. Observer 5 is a minimizing junction for both triples. The actual paid histories attain both bounds. The theorem uses the recorded boundary over the exposure and places no restriction on earlier proposed paths. [Reader](read.py) · [Checked component arithmetic](Work.lean)

### An independent closed circuit

On the same waiting-5 mounting, a single release from **every other working site** attained the shortest distance in payments. The 37 sites cover distances one through six with multiplicities **3, 6, 12, 11, 4, 1**. In every case the recoverable surplus at 5 was one. On a separate mounting, one unit travelled around 5–0–3–6–9–24–27–16–5. Compare it with a 5–0–5 return and with holding the initial grant at 5. The net residue occupies eight, zero and zero edges respectively. In all three cases 5 could pay exactly once and then refused. The dated histories, including the changed ready doors, distinguish the circuits. [Loop and all-source records](scale-books.json.gz) · [Reacquisition](scale.py)

The eight-edge cycle is also the shortest simple cycle on the measured working graph. The reader removes each edge in turn and checks the shortest alternative path between its ends. A nonempty set of nonzero residues with zero divergence everywhere cannot have a leaf, since one nonzero edge would leave an uncompensated residue. It contains a cycle and therefore uses at least eight edges. The measured circulation attains this lower bound. It supplies an independent sector on which to test a *physical energy calibration*. A common scalar function of the affordable withdrawals at 5 gives identical values for the circulating and held preparations.

**Do all links have one physical price?** Forty-eight closed circuits and six open price differences suffice to recover all 54 link prices on this roster, given additive reciprocal energy on prepared links. Closed circuits alone leave six independent prices undetermined. Every closed-circuit measurement can agree while the forecast for a held pair at 32 and 5 changes. [Inverse calibration and native controls](tomography/README.md)

**Scope.** These costs refer to a current integrated over a payment history. A static energy depending only on the three independently calibrated physical distances must agree when those distances, source properties and surroundings are matched. Assigning a common nonzero energy per observed transfer here would already fail that test. The physical comparison needs an independently measured geometry and a static colour flux on a common preparation. [Physical transfer and static-work premises](../README.md) · [Controls on the Level 202 guide](../native/README.md)

Run `python3 -IBS read.py` for the cold audit. Use the reference-law Python environment for `python3 -IB acquire.py` and `python3 -IB scale.py` to reproduce both archives.
