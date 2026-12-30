# Can a remote purchase change the ruler without reaching either clock?

**1, 2a and 2b.** Run level-indexed repair v0.1 on the bounded Level 202 patch, seed 1477. The final law remains open. Use the same settled account after [the single source flight](RANGE.md). Keep the bid at six throughout. Reacquire from the law with both service orders. Compare every original with the archived purchase before any new treatment.

## Prior evidence and selection

We used the [earlier books](range_pulses.json.gz) at six, twelve and 97 to infer which stations had occupants and which way they would pay next. No new treatment records enter the selection. Starting with the two paired paths in [the earlier checker](range_check.py), trace both final receipts backwards through every earlier local entry and each matched payer. The union uses 12, 27, 31, 44, 46, 69, 71, 96, 98 and 129. All ten start occupied.

Among the 272 stations with an inferred occupancy, keep the 204 where buying one grant first should leave all ten untouched. The forecasts under this restriction form six classes of changes in the three work numerators. Reacquire one case per class. Choose a shortest preliminary purchase, using 307 in the zero class as a silent control for 313. Add the excluded purchase at 67 to test detection of contamination. This is a deliberately selected test of the forecast. Frequencies across the menu do not estimate population rates.

## 1 · Predict a settled book from other books

For each extra purchaser z, settle one grant there, then six at i on separate copies. Count all issues by station. To predict them, start with the recorded purchase at i before perturbation. Follow one extra grant from z on the doors left by that purchase until the first vacancy or collector. Add that vector of issues to the earlier one, then subtract the one-grant vector on the original account. This uses order independence of total settlement counts. Check the full vectors on the new releases. No chronological order or physical duration follows from that identity.

## 2a · Hold the local bid fixed

Call the links 27–44, 69–96 and 46–71 A, C and E. Use the [same two-way price](RANGE.md), so length squared equals the tabulated numerator divided by 18. The six totals in each row count only issues during the later purchases, in buyer order 27, 44, 69, 96, 46, 71.

| Extra buyer | Earlier issues | Class size | A, C, E | Later totals |
| ---: | ---: | ---: | --- | --- |
| 307 | 0 | 174 | 12, 12, 12 | 382, 429, 399, 329, 354, 331 |
| 313 | 0 | 9 | 11, 11, 13 | 451, 437, 407, 357, 441, 374 |
| 115 | 1 | 7 | 11, 12, 14 | 428, 455, 453, 329, 408, 331 |
| 127 | 7 | 11 | 12, 11, 14 | 430, 443, 455, 399, 402, 369 |
| 268 | 3 | 1 | 12, 13, 12 | 380, 427, 397, 380, 352, 382 |
| 229 | 1 | 2 | 13, 13, 12 | 460, 429, 428, 351, 405, 345 |
| 67 | 83 | Excluded | 12, 11, 14 | 358, 361, 355, 347, 316, 317 |

## 2b · Hold the histories fixed

On the six retained cases predict identical signed pasts through the second receipt at 69 from 44 when 69 buys, and through the second receipt at 27 from 46 when 27 buys. Check the funding cuts, earlier purchases, both ends of all relevant messages, ordered intakes, widths and issue positions on the two paths in each case. Test the actual records. A path missing a passage, changed grant, changed argument or changed prefix loses that comparison. Expect 67 to fail the isolation check.

The interval between common endpoints must agree along both paths. If handling repeats on equal causal pasts, the price order reversals should decide whether a strictly increasing round trip time in work length can fit. Allow different functions on different preparations, in one unit. Test C against A on 268 and 127 and E against A on 313 and 229. Preserve changed records, failed predictions and any surviving interpretation. This test assumes an additive propagation and processing model. It does not impose it on the law.
