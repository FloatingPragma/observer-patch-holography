# Can one electric increment be assigned to each ternary handoff reading?

**The only real increment depending solely on the ternary handoff reading that fits all 49 calibrated relay cycles is zero.** Each relay can have its own three real reference readings. The conversion from a ternary increment to a real difference must be transferable across the relays. The proof permits any such conversion, with independently chosen positive and negative gains. Even at 32676887 alone, a common nonzero gain for its three positive increments is impossible. The signed handoffs themselves are real observations of a conserved quantity modulo three. [Mario Poneder's one-contact handoffs, PR 1442](https://github.com/FloatingPragma/observer-patch-holography/pull/1442) · [Paid ternary calibration](../../../../experiments/particle_identification/charge/README.md)

### The three references are the same each time around

Use the measured Level 202 chart. At each neutral relay U beside a calibrated signed station, aim **all three** neighbours at U in every arm. For each of U's three initial doors $h$, give it one grant. An occupied U pays neighbour $S_h$ and advances; a vacant U holds its grant, buys nothing and keeps its initial door. We check all three neighbours' first return directions, U's holdings and ready door by task prices, and the selected neighbour's holdings by a return to U bought on an independent copy. Each transfer has paired debit and credit entries.

The foreground is the occupied issue through door $h$. Against the blank with door $h+1$, its full ternary difference $q(S_h)$ moves to the recipient. Against the blank with door $h$, the same foreground ticket puts $q(S_h)$ at the recipient and leaves its negative at U. Subtracting those two contrasts removes the foreground. The two blanks themselves have empty science books and end with identical holdings; their ready door at U differs. The apparatus and all three neighbours' settings agree. Cycling through the three comparisons reuses the **same three blanks**. We repeated all 294 preparations per intake priority at physical collar widths four and seven. These are independently prepared trials on local clocks, and no external electric meter was used. [Plan](PLAN.md) · [Receipts](books.json.gz) · [Independent reader](read.py)

| Enrolled neutral relays | Calibrated increments, up to order | Example U |
| ---: | --- | --- |
| 3 | +1, +1, +1 | 32676887 |
| 4 | −1, −1, −1 | 32670721 |
| 42 | −1, 0, +1 | 32674305 |

### The finite implication

Let $E_0,E_1,E_2$ be the readings of any fixed real meter on the three blank preparations at a given U. They can be conditional means of a noisy meter under one common enrollment. The three signed differences $E_h-E_{h+1}$, with cyclic indexing, sum to zero. To interpret the ternary handoff through a transferable scalar rule $f$, these differences must be $f(q(S_h))$. The first two rows force $3f(+1)=3f(-1)=0$ over the reals. The mixed row then forces $f(0)=0$. In isolation the mixed row admits the usual nonzero signed increments; it is a discriminating control. [Checked implication](DoorCycle.lean)

For example, U = 32676887 pays 32676882, 32676884 or 32676880 on its respective single-grant foreground. All three calibrated increments are +1. A proposed real gain $e$ at every door has an RMS discrepancy of **at least $|e|$**, however the three real baselines are assigned. If integer gains must reduce to +1 modulo three, some edge must instead have gain at most −2. A modulo-three phase can close perfectly around this cycle. A real electric interpretation would have to measure the additional information choosing the branch or establish a different coupling. [Frozen values](readings.json) · [Related same-target work measurements](../work_null/target/README.md)

For OW-01, OW-12, OW-20 and OPH-07, this removes a proposed identification of the conserved three-valued meter with electric charge. It does not settle physical charge quantization, constituent thirds, electrostatic force or transport of a gauge current. The next comparison is an independently calibrated, charge-odd force or phase on the *same exposed target* for the three reference doors. A phase measurement requires an independent way to count whole turns before it can supply a real-valued increment. [Addressed phase and coverage](../TURN.md)

From this directory run `python3 -IBS read.py` to check the records with the standard library, and `../../../../../../../.venv/bin/python -IB acquire.py` to reproduce them from the reference simulator. From the repository's `Lean/` directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/charge/coverage/door_cycle/DoorCycle.lean`.
