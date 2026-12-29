# One surplus can fill either absorber. Two can fill both.

**A single marked issue from 158 leaves enough work at either 390 or 1640 to pay a witness for one further grant. The other target needs two.** Turning only the relay’s first door exchanges their roles. Keeping that door fixed and adding one unit at the relay gives **both** targets a marked deposit on the same trial. Both then pay separate witnesses at the one-grant bid. [Native books](books.json.gz) · [Protocol](PLAN.md)

### What the observers record (2a, 2b)

| First door at 155 | Grant at 158 | Extra resident work at 155 | 390 receives | 1640 receives |
|---:|---:|---:|---|---|
| 148 or 138 | 0 | 0 | Nothing | Nothing |
| 148 | 1 | 0 | Marked | Nothing |
| 138 | 1 | 0 | Nothing | Marked |
| 138 | 0 | 1 | Nothing | Unmarked |
| 138 | 1 | 1 | Marked | Marked |

The source bit is enabled in this table. Erasing it removes the mark everywhere while preserving every work receipt. Both no-reserve directions use exactly one source issue. At the fixed 138 setting, 155 receives this issue on its first credit before its first opportunity to pay. With the extra reserve it issues through 138 and then 148 on the same visit, carrying the newly received bit on both payments. With the reserve alone it pays 138 while it still has no source mark.

The selected guides after the shared 158→155 contact are 155→148→243→246→245→202→219→222→221→196→387→390 and 155→138→143→136→1553→1648→1655→1652→1659→1642→1647→1640. They share no station after the fork.

Both targets begin vacant and retain the payment without issuing. Each occupied target has a single incoming credit at clearance. At 390 the last payer is 387; at 1640 it is 1647. Each receipt is twelve physical contacts from the source and arrives on the twelfth native half-service. The two receivers are 22 physical contacts apart. The distance check uses the complete Level 202 contact geometry. The service index certifies the signal bound and is separate from either receiver’s clock.

On fresh copies after clearance, give **both targets the same bid**, zero, one or two, and allow each to pay once. The target’s ready door and assay are independent of which source or relay arm ran. Witness 385 records 390’s payment if it can be made, followed by its paid closing receipt from 192. Witness 1577 records 1640 if it pays, then its closing receipt from 1582. A miss gives the pilot as the witness’s first receipt. On the double absorption both witnesses record their target first and pilot second. Zero never suffices. Two grants suffice even at a vacant target. The native replay includes all 36 joint bids.

### Why this is exclusive, and what splits

Let the available surplus be the sum, over working stations, of the positive part of holding minus one. An ordinary issue consumes one such unit at the payer. Depositing into a station with a resident releases at most one surplus there. A previously vacant station keeps the deposit and releases none. Consequently each first absorption at a vacant site consumes one unit of total surplus. With one initial surplus and no additional funding during flight, at most one of the vacant targets can be filled. The two guides attain either choice. In the two-surplus preparation, both incoming tickets carry the source bit and the second unit of purchasing power was supplied at the relay.

At the fixed 138 door, the extra deposit caused by turning on 158 goes to 1640 when the relay starts without a reserve. If 155 already has a reserve, turning on 158 instead adds the deposit at **390**. In that second comparison 1640 still gains the source mark. The four preparations measure the causal change in each target’s purchasing power without assigning distinguishing serial numbers to two units at the relay.

For one surplus, mix the two tested door settings with any weights $p$ and $1-p$, with $0<p<1$. The measured single-target detection probabilities are $p$ and $1-p$ up to the naming of the ports, and the joint probability is zero. This reproduces the exclusive output count used in an ideal single-photon anticorrelation test. Here the opening door selects the entire route. Interference under a phase change at a recombining instrument would be a further comparison. [Optical anticorrelation and interference with one source](https://doi.org/10.1209/0295-5075/1/4/004)

The law, chart, collectors, receiving priorities, source placement and off-guide ready doors use the standard bounded Level 202 reference. The experiment deliberately prepares one resident at each working station except the vacant targets and witnesses, sets the guide and assay doors, and varies the stated funding. All science payments until clearance are unrestricted. There is no loss. These are different stock and hand preparations from the [ordinary stock-four front](../README.md), where other paying traffic already exists. The experiment establishes an exclusive, spendable absorption with one prepared surplus. It also shows why one source mark can accompany two absorptions when the medium supplies work. A polarization or quantum-field inference requires a further measured premise.

The [complete Level 5 replay](LEVELS.md) reproduces all twelve capture histories and all 36 joint bids by physical payer, recipient and local clock. On Level 4 the same turn at observer 136 reaches a different receiver.

Run `python3 -IBS read.py` for the independent contact-geometry, ticket and witness checks. Run `python3 -IB capture.py` to repeat the native experiment. [Reader](read.py) · [Acquisition](capture.py)

[Two extensions reach 237 through the same final inlet](common_receiver/README.md). Both save the same work on its first local receipt. The inlet at 170 preserves the route.
