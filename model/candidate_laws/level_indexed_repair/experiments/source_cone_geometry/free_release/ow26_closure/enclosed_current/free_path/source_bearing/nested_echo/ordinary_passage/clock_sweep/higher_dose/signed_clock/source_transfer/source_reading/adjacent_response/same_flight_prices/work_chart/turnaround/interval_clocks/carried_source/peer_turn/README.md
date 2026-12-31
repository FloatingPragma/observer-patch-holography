# One receipt interval at 12 encloses a separately funded turn at 16

Observer 12 received the [weighed grant](../README.md) from 27 on its credit 161 and took its next receipt, from 5, on credit 162. On matched copies of the bounded Level 202 preparation a separate loan was admitted at 16 just after the grant’s fourth transfer. With three or six grants, observer 16 paid 33, 7 and 29 once each on its own credit 89. Matched issue and receipt tickets place all three payments after 12’s first receipt and before its second. One or two grants, and three grants admitted after the eleventh transfer, left no entry of 16 inside that interval. All seven arms followed the [registered forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/fc0a4da3d5) in both native service orders. [Protocol](PLAN.md) · [Signed books](books.json.gz)

| Arm | Loan at 16 | Transfers | Payments by 16 inside 12’s interval |
|---|---|---:|---|
| source-only | none | 32 | none, 16 has no entry |
| early/1 | one grant after the fourth source transfer | 249 | none |
| early/2 | two after the fourth | 299 | none |
| early/3 | three after the fourth | 321 | 33, 7, 29 |
| early/6 | six after the fourth | 359 | 33, 7, 29 |
| late/3 | three after the eleventh | 321 | none |
| motor-only | three, with no source grant | 304 | 12 has no such interval |

**2a · What each observer reads.** Observer 12 numbers the receipts in its own journal. The grant from 27 arrives on credit 161 and the return from 5 on credit 162. Observer 16 opens at credit 86. After the three-grant loan it issues once on each door, takes receipts from 7, 29 and 33 on credits 87, 88 and 89, and then pays 33, 7 and 29. Each of these readings needs only the observer’s own book.

**2b · The order the observers can agree on.** The nth issue on a directed contact matches the nth receipt on it, and each home orders its own entries. An entry lies inside 12’s interval when such steps lead from 12’s first receipt to it and from it to 12’s second receipt. On early/3 and early/6 the request runs 12→5→0→7→16 and the acknowledgement 16→29→14→5→12. The three receipts at 16 and the full turn that follows them lie inside. The three opening issues of 16 follow the admission and have no ticket from 12 behind them. One receipt interval at 12 therefore encloses two receipt intervals at 16. The enclosure is read from the journals of the seven homes on the two chains, with no outside label. The empty intervals of the other arms use the complete books. The comparison orders entries and assigns no duration.

**1 · What the joint books keep of the source.** In each of the five joint runs, the earliest matching ticket on each successive contact recovers all 32 signed transfers of the source grant from 27 to 207. Removing every other entry returns the uninstrumented book at every home. The route never visits 16. The books do not say which unit travelled it. At 5 an arrival from 0 and one from 14 precede issues to 12 and 14. If each home passes its surplus on first in, first out, the source’s label follows the registered route to 207 and one loan unit rests at 250 after 112 transfers. Exchange the two at 5 and the source’s label rests at 250 after 117 transfers, while the loan unit completes the route to 207 after 27. Both assignments satisfy every signed entry of early/3.

**Controls.** With no loan, observer 0 makes a full turn to 7, 3 and 5 inside the same interval. The criterion therefore asks for all three payments of 16. The late arm has the same count as early/3 on each of the 232 directed contacts and puts no entry of 16 inside the interval. Equal funding gives a different dated order. The joint early/3 books differ from the sum of the source-only and motor-only books on 47 directed contacts, with 321 transfers against 32 + 304. The two purchases interact.

**A reading taken after acquisition.** `period_ratio.py` was not part of the forecast. For each arm it lists every constant ratio of 16’s receipt period to 12’s that the complete signed order allows, with a free offset between the two journals. Early/2, early/3, late/3 and motor-only allow none. On early/3 a later receipt interval at 16, credits 92 to 93, encloses the interval 163 to 164 at 12, the reverse of the first nesting. Early/1 allows ratios below 1/2 and early/6 ratios between 1/4 and 3/8.

This is level-indexed repair v0.1 on the bounded Level 202 patch, seed 1477, for one opening and both native service orders. The apparatus admits the loan at a registered cut of the source’s flight and gives the grant no stop or preferred exit. The result is a causal order between the journals of 12 and 16. Proper duration, an autonomous clock period and the identity of the travelling unit remain open. The final law remains open.

Run `python3 -IBS read.py` and `python3 -IBS period_ratio.py` here. In the reference simulator environment, `python -IB acquire.py` reacquires all seven arms in both service orders and compares the complete decoded archive.
