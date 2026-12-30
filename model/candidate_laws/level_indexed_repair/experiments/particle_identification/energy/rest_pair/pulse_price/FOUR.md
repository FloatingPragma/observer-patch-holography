# Four local contacts identify all eight prepared cases

**The buyer M can read which catches are occupied and whether the buyer itself began occupied.** Its first four entries in one exposure predict the separate job price and both of [W's original clock brackets](../conjugate_probe/README.md). Three entries leave a tie. No message label is needed on the original apparatus.

This is level-indexed repair v0.1 on the bounded Level 202 pair apparatus. The final law remains open. M is observer 32674307. It receives through the last left guide L (32676868), the last right guide R (32674328) and W (32674310). Each record names a payer or a payee. Only these contacts, their local order and the fixed protocol enter the detector.

## 2a · The reading

Prepare a blank, A, B or the pair. Set the buyer's opening holding to zero or one. Let the preparation settle. Give each probe donor one grant and the clock buyer K its drive in the same purchase. Settle the ordinary repair. Leave every payment in place. The laboratory supplies the contacts, ready doors, funds and launch protocol.

On M's first four new entries, stop counting incoming payments at the first issue.

1. With one receipt before issuing, M began occupied. With two, it began occupied exactly when entry four is another issue. With three, it began empty on this menu. Call the opening answer h.
2. Read a = 1 if L paid M before the first issue. Otherwise read zero.
3. Read b = 1 if R paid M before the first issue and before any receipt from W. Otherwise read zero.

The reading predicts the old job price max(0, 2 − h − a − b) in grants. At W the expected counts for A first and B first are (a, b) for an empty M and (1 − a, 1 − b) for a resident. Each count is the number of M receipts strictly between two receipts from K on a separate copy. [Why the signs reverse](README.md#2b--withhold-w-and-the-initial-holding)

| M begins | Blank | A | B | Both |
| --- | --- | --- | --- | --- |
| Empty | W R out W | L W out R | R W out W | L R out W |
| Occupied | W out R out | L out W out | R out W out | L R out out |

These are contact types on the restored opening with descending inlet priority and 13 clock grants. Each “out” is an actual payment. The table shows why three entries cannot decide the joint question. Both double captures start L, R, out, but one predicts (1, 1) and the other (0, 0). That tie occurs at both native priorities with the corresponding order of L and R.

## 1 · Why the fourth entry is enough

M keeps its last unit. It starts with at most one, receives no external grant in this exposure and can pay through all three doors in one visit. With a resident the first nonempty intake is enough to start issuing. With no resident, one receipt can wait for more. In either case M holds at most four when it first issues. After this group of issues it has one left.

If r receipts precede that group and it contains d issues, the opening holding is 1 + d − r. A later receipt closes the group on M's book. With one receipt, the very fact of issuing proves h = 1. With two, the next entry distinguishes one issue from two. Three preceding receipts could in general be ambiguous. Here the two probe signals can arrive together before the first W payment. A resident then issues before W can add a third input. If neither signal arrived early, only W and the side path through R can start that intake. The three-receipt case on the tested menu requires an earlier waiting receipt and an empty start. The replay checks every case, including that the necessary entries arrive.

The left input has no competing early payer on these openings. The right input does. K can reach the right guide through 32674332 and 32674335. With side door one its payment can reach M in the same intake as W. Ranking W first separates this background from an earlier response through B. A different guide, delay or intake rule needs its own check.

## 2b · Test the limits of the decision

**One fixed label.** In the [first test](INLET.md), a bit on the right probe donor reaches R early through a filled B. Marking 32674332 instead distinguishes the interference. The first six entries give the holding by the full issue group. The four-entry shortcut also works retrospectively on both sets of 1,296 exposures. Propagating the bit from the original marked site through the unmarked contact orders reproduces every byte. This label is optional apparatus.

**Change the priority.** The [prospective unmarked comparison](PRIORITY.md) includes all six orders at M, the two background priorities, three side doors and K drives of 12 and 16. The probes start together with K or settle before K starts. For each trap independently choose a flight, a direct deposit or a vacancy. On all **2,592** exposures with W ahead of R the four entries recover the opening class, the measured bid and both ordered counts on the apparatus without withdrawals. On the other 2,592 there are **192 errors**, all with side door one. The rule underprices the job by one in each error. These include 96 left singles as well as blanks at empty and occupied buyers.

For example, with R before W and side door one, an empty M can read the identical entire book on a blank and on a B flight. Those preparations need two grants and one grant respectively. No function of that unmarked M book alone can recover both prices. A bit suffices in the tested two-priority inquiry. Changing the apparatus can remove the ambiguity without transmitting the bit.

**Match the published apparatus.** The [restored comparison](MATCH.md) prepositions unused launch doors exactly as in the earlier [restoration test](../reset.json.gz). The side door is zero. Both native priorities work. All **168** exposures give the correct eight-way decision, separate bid and two counts from the [independently recorded withdrawal experiment](../conjugate_probe/books.json.gz). This checks a transfer between two different clock purchases. The original brackets use withdrawals. M's exposure uses none.

The 168 exposures cover seven preparations (one blank, three flights, three direct substitutes), two buyer settings, two priorities, two collar widths and three doses. These repeat a finite set of cases. Direct deposits reproduce the complete later books of the corresponding flights in this matched apparatus. The earlier capture records differ. The result identifies occupied arms on this instrument. It supplies no intrinsic period, electric calibration, electron identity or physical mass scale.

## Reproduce

Run `python -IBS inlet.py` and `python -IBS four.py`. The [label reader](inlet.py) checks propagation along the recorded contacts. The [four-entry reader](four.py) receives just the four bytes and the local chart. The audit reconstructs full service separately and checks the answers against experimental purchases. For native replay run `python -IB acquire.py` separately with `--inlet`, `--priority` and `--match`. Each repeats with the independent service order reversed.

| Records | SHA-256 |
| --- | --- |
| [Two fixed label positions and blank](inlet.json.gz) | `b76456fed1a70c3e714311c5727b29e1648bb2b815c262254e434c978ac803e9` |
| [All six orders](priority.json.gz) | `e6200c5136ce9c36eee7cb08fe8bdd8d79eaf7730cc79d6821b9a98f3283e16d` |
| [Restored apparatus](match.json.gz) | `e3cb1e7137bff9fc04a631eac99794790e4d7c601aeb6d59ae2e3767c2af0a55` |
