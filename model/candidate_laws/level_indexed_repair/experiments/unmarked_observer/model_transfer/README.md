# Predicting the effect of an earlier payment

The laboratory starts with one of 1,944 previously calibrated preparations. It may give station 8 one extra unit and let it clear. Observer 0 learns neither which preparation was used nor whether 8 received that unit. Can 0 still forecast two four-unit experiments? **Yes.** After one diagnostic grant of 178 at 0, its own paid-or-received entries suffice. Observer 0 can announce both forecasts at entry 155 in 3,886 of the 3,888 cases. In the two remaining cases it waits for entry 161. All **7,776** predicted six-outlet count vectors agree with the actual records. [Results](result.json)

## How an observer gets the predictions

The earlier empirical dictionary rejected all 1,944 preparations changed by the extra unit. Here the only empirical preparation input is the original set of 1,944 lists of 38 next paying sides. A working station’s last paid door determines its next one under cyclic service. The predictor receives the fixed graph, the known starting condition of one retained unit per working station, both possible prior interventions and the specified later exposures. It derives a dictionary **before opening any of the diagnostic or four-unit records**. [Original calibration](../../three_source/README.md) · [Earlier transfer control](../transfer-summary.json) · [Prediction code](model.py)

1. If the prior unit is present, exactly one station at a time can spend it. Follow its successive payments to a collector and turn each payer’s hand once.
2. For the 178 units at 0, apply the ordinary alternating-lane visits until clearance. During a visit each station pays through at most three successive doors and receives on the opposite visit. All 0’s payments in one visit have the same direction, so the number of entries in that visit determines their paid-or-received bits. Contact priorities and carried labels do not change that binary reading. An initially empty visit before 0 gets service writes no entry.
3. From the resulting paying sides, compute the six outlet payments for each proposed four-unit exposure, (2,1,1) and (1,2,1) at stations (0,1,8). The terminal counting theorem allows these four units to be followed successively. The native experiment admits each four-unit batch at once after clearance. The observers at 32–37 count the payments on their collector contacts. [Counting theorem and service rule](../../../RULE.md)
4. Observer 0 receives the derived dictionary. It stops at its 155th paid-or-received bit if the prefix fixes the two forecasts. If the prefix still allows two answers, it keeps reading until only one remains. It needs the externally supplied start of the diagnostic, and can then operate without an absolute clock reading, a clearance message or a report that station 8 was funded.

## A pair that forces the read to continue

On opening 1879, compare two preparations with different old grants at (0,1). Each receives the extra unit at 8. **Their first 160 paid-or-received bits agree**, including 58 receipts. The first 159 full compact payment bytes also agree. At entry 160 both receive, on different incoming slots. At entry 161 their paid-or-received answers finally separate, on the same contact between 0 and 11. Waiting for this extra bit was a prediction from the service rule. Fresh native settlement reproduces both complete books. [Signed local events and full books](tie-books.json)

| Original grants at (0,1) | Observer 0’s entry 161 | Own receipt clock | Later outlet counts at 32–37, for either held setting |
| --- | --- | --- | --- |
| (4,4) | Receives from 11, notebook entry 388 | 168 → 169 | (1,1,0,1,0,1) |
| (118,5) | Pays 11, notebook entry 868 | 351 → 351 | (1,0,0,1,1,1) |

Thus 161 entries are necessary in the worst case for this binary detector and this two-intervention menu. An observer forced to guess at 155 can answer both settings correctly on at most 3,887 of the 3,888 preparations. The result removes the need to train on any altered opening. Predicting further interventions, removing the original 38-side menu or identifying an intrinsic state of a freely propagating particle remains open.

Run `python3 -I -B check.py` from this directory with the candidate’s Python environment, NumPy and native compiler. It builds the forecasts, replays the two full ambiguous histories through the native kernel, and checks every prediction against the six-outlet books already acquired. The two actual initial credit counters are available to the verifier and withheld from the local reader. [Verifier](check.py)
