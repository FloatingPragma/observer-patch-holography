# Two-way pulse timing while the source survives

Observers 124 and 101 each send a pulse directly to the other whenever their ordinary three-port rotor next points to their partner. Both stations get six grants together after the original source has settled. From then on, the native repair runs unattended. The observers can identify each pulse by direction and occurrence on this single edge. The full books contain the matching issue and receipt.

**What do their clocks read?** Each observer first dates a pulse by how many incoming payments it has recorded. At emission this is its most recent receipt count. Each table entry gives the spacing from the first pulse to the second, as **emitter ticks → receiver ticks**. The last column counts pulses in the two directions whose arrivals provably precede any change of the opening B/C work prices.

| Opening, six grants at each transmitter | 124 sends to 101 | 101 sends to 124 | Pulses with opening prices |
|---|---:|---:|---:|
| Blank, both landmarks vacant | 2 → 1 | 1 → 2 | 3 / 2 |
| B holds work, one donor grant | 2 → 1 | 1 → 1 | 3 / 2 |
| C holds work, one donor grant | 2 → 1 | 1 → 1 | 2 / 2 |
| B holds work, two donor grants | 2 → 1 | 1 → 2 | 4 / 3 |
| C holds work, two donor grants | 2 → 1 | 1 → 2 | 3 / 2 |
| B holds work, three donor grants | **1 → 1** | **1 → 1** | 4 / 3 |
| C holds work, three donor grants | **2 → 1** | **1 → 2** | 3 / 2 |

The two three-grant sources give different first intervals on identical links. A second forward interval still fits before either work price changes. B gives 1 → 1 again. C now gives **1 → 1** after its first 2 → 1. The blank reproduces the reciprocal pair from the first C interval. Knowing the two opening work prices alone is insufficient to predict this first spacing. On the three-grant B preparation the [original source report](../../../README.md) has also reached 124.

**Change the clock reading on the same tickets.** Both local journals count outgoing payments as well. At emission, adjacent pulses are exactly three outgoing payments apart because a rotor uses three ports. At the opposite station count *its own* outgoing payments between the two pulse arrivals. For the first interval both stations read **3 → 3**, in both directions, on B3 and C3. That second comparison uses precisely the signals that gave 2 → 1 and 1 → 2 in C3 receipt counts. Reading the clock at an emission to the last incoming tick also leaves the phase within that tick unresolved.

**Change the drive.** The stations receive initial budgets of 8 and 4 grants on additional copies, then 4 and 8. All twelve grants are admitted before any pulse is issued. With one donor grant, the 8+4 mounting gives 1 → 1 forward and 2 → 2 back on both source arms before the price contrast is lost. The 6+6 and 4+8 mountings give 2 → 1 forward and 1 → 1 back. On both three-grant sources, all three mountings agree on their first pair of spacings. With 4+8 on C3, only the first return pulse can be certified before the vacant landmark's first receipt.

**How the source stays measurable.** Separate work bids immediately before and after each whole exposure establish the local job prices. An occupied payer retains its last unit. For each qualifying pulse, the reader checks whether its arrival lies in the causal past of the first later incoming payment at each initially vacant landmark. A landmark with no incoming payment stays vacant. On the blank the check covers both vacancies. The proof orders local entries and follows individual issues to their receipts. No scheduler duration enters a reading.

These results provide two observers, two transmissions in both directions, a source reversal and a direct route with known ticket identities. The source funding, chamber preparation, guide settings and transmitter budgets are supplied. The rotor period in issues and all arrival counts follow from ordinary repair. The relative rate in calibrated proper time remains open. A periodic local standard independent of both the funded issue stream and incoming traffic would let each station date these same pulses and test their propagation time.

Run `python3 -ISB read.py` for the independent [receipt checks](read.py). In the reference simulator environment, `python3 -IB acquire.py` reruns all 24 transfers on collar widths 14 and 18 and compares them with the [archived journals](books.json.gz).
