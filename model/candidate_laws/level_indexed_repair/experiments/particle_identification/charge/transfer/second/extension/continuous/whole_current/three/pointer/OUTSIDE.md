# Seven exterior observers can read the hidden preparation

**In all 100 preparations the seven neighbours recovered the exact number of direct grants at each of the five interior stations.** The decoder sees neither the interior workers' books nor the funding lists. It uses the earlier exterior payments, a matched blank and a new inquiry made entirely from outside. The interior workers independently recover their own counts by subtracting payments received from payments made between settled cuts.

## 2a and 2b · The comparison

Use 32674325, 32674326, 32674377, 32674404, 32674420, 32674430 and 33360904, on the [live five-worker detector](README.md). For each of the 25 inlet programs on each of four openings, let service clear. Then give 32674325 one grant thirteen times, clearing each before the next. The seven report only their compact issues to the strip and receipts from it in each interval. The examiner supplies the interval boundaries. Neither a synchronized duration nor a report of a silent tick enters. The station and length were chosen by exploring the principal opening. The [test plan](OUTSIDE_PLAN.md) fixes both before the two-width native comparison.

First recover the position after preparation from **fresh** exterior counts alone. Try all 144 calibrated positions. On $u_0$ after the 1940 pulse, positions 98 and 100 still fit the count equations after twelve inquiries. Only 100 fits after thirteen. This is a limit for this reader. Other information in the books might allow fewer inquiries.

| Hidden two-component input | First unique inquiry | Position | Earlier exterior correction | Change from blank 23 after correction |
|---|---:|---:|---:|---:|
| $u_0d_0$ | 4 | 97 | 73 | 1 |
| $u_1d_1$ | 7 | 94 | 118 | 97 |
| $u_2d_2$ | 3 | 87 | 15 | 49 |

All three cost fourteen accepted payments. The table repeats across openings. No component has to be separately inspected. These are composite test programs. Their confinement and an electric interpretation remain open.

## 1 · How the count equations work

For a single C grant starting at position zero, record which outside station receives the exit. Continue around the original 144-cycle with the outside absorbing. Write $F(x)$ for the cumulative seven counts through $x$ purchases, extended by adding $(3,55,21,1,8,1,55)$ per full cycle. Direct enumeration on the measured doors verifies the following for each inlet $i$ and position $a$. Its exit vector minus $F(a+g_i)-F(a)$ is a fixed vector $c_i$ independent of $a$. Here $g=(1,3,8,21,55)$.

During live service, treat every outside payment into the strip as an input, including a returning payment. This gives the same counts at clearance as admitting those inputs first and letting the strip settle with absorbing exits. Moving the credits earlier preserves legality of the recorded order. The complete counts are independent of legal order by the [first excess argument](zero/README.md). Therefore with cumulative incoming counts $n_i$ and observed exit counts $y$, keep a proposed start $a$ precisely when

$$y-\sum_i n_i c_i=F(a+\sum_i n_i g_i)-F(a)$$

at every examined cut. With offsets fixed in advance, no two such count differences separate even parity for every possible start. Three offsets 16, 43 and 61 separate all starts. This finite discrimination check makes no assumption that those offsets can be selected when the surroundings react. The live test uses only the offsets actually measured.

## 2a · Recovering all five inputs

Decode the blank and final positions on matched preparations. These determine each worker's partial turn. Each has at least one exterior payee that hears from just that strip worker. From the number of earlier payments to that payee subtract its occurrences in the partial turn. What remains counts complete turns. This reconstructs all issues, including internal ones. The measured exterior entries provide the remaining credits. Per worker the issues minus the credits give the direct grants because its opening and closing holdings are one. This second step needs the **earlier** exterior books. It can separate a full cycle from a blank even when the final positions agree.

[Fresh inquiries](exterior.json.gz) · [Earlier payments](parts.json.gz). Run `python3 -IBS outside.py` to verify the decoder, every recorded payment and the comparison against the withheld input lists. Run `python -IB exterior.py` for native acquisition of 1,300 inquiry intervals at both collar widths.
