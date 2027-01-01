# A and Y predict a change at a hidden relay

**2a and 2b · OPH-09 and OW-27.** On a bounded Level 202 instrument, observers 3 and 7 use only two earlier purchases to predict how much work each will record when a branch between them closes. They also predict what observer 0 will count. All **48 turn counts** match. The work response changes even though the same three return paths still cost observer 8 one, two and three marks.

[Predictions before acquisition](PLAN.md) · [Original survey](../branch/README.md) · [New books](books.json.gz) · [Exact reader](read.py)

## What the two purchase records tell us

Call 3 and 7 A and Y. Each buys a release on a separate copy after clearance. Each reports how many full turns it makes per purchased unit at either site. Combine those four numbers into $G$, with rows for observers and columns for buyers. The first survey uses 5,894 units per purchase without 35, or 29,778 with 35. The response is symmetric. Its inverse $K=G^{-1}$ gives $D=-1/K_{AY}=18/7$ in both cases.

Why does this number locate an intermediate observer? Assume a finite three-door tree with any unused door paying the collector. At restoration, each turn spends three and returns one to each working neighbour. A passive branch sends back a fraction $r=1/(3-r_1-r_2)$ of its input, where the two outward branches have return fractions $r_1,r_2$. From zero for an exit, induction gives $0\le r<1/2$.

Eliminating side branches leaves each hidden path station with diagonal $d=3-r$ and unit coupling to each path neighbour. With $m$ hidden stations, the off-diagonal of $K$ is minus the reciprocal of their tridiagonal determinant. The endpoint cofactor is one since there is a single path. The determinant starts at 1 for adjacent endpoints and $d_1$ with one relay. It then obeys $D_j=d_jD_{j-1}-D_{j-2}$. With two relays it exceeds $21/4$ and it increases thereafter. Hence $18/7$ implies **one relay**. Its side branch returns $3/7$ of what the relay sends into it. Reading observer 0’s older book confirms that ratio on the purchases by A and Y.

## Close the side door to returning traffic

The laboratory supplies the intervention. Keep the main path and change the relay’s third destination to the collector, omitting 5, 12 and 14. The old relay contributes $-\mathbf1\mathbf1^T/D$ to $K$. The changed one contributes $-\mathbf1\mathbf1^T/3$. Every other term stays fixed, so

$$G_{\rm new}=(K+\mathbf1\mathbf1^T/18)^{-1}.$$

All four response fractions decrease. Keeping the same path length alone would miss this change. The two buyers can now compute the predicted turns at either end for a restoring purchase. If those turns are $a,y$, the relay makes $(a+y)/3$ turns.

| Additional side at 18 | Buyer | Units | A turns | Y turns | Relay 0 turns |
|---|---|---:|---:|---:|---:|
| No | A | 7,343 | 3,288 | 576 | 1,288 |
| No | Y | 7,343 | 576 | 3,960 | 1,512 |
| 35 | A | 37,149 | 16,648 | 3,008 | 6,552 |
| 35 | Y | 37,149 | 3,008 | 20,680 | 7,896 |

The laboratory chose the budgets on the known apparatus. The independent check of restoration is essential. All sixteen full purchases return every door to its earlier setting. All sixteen controls one unit short fail. At the buyer, door 0 gives the same count on both budgets while door 1 records one less on the control.

## Observer 8’s own dates

Before buying, repeat the [free release](../README.md) with 300 extra at 19 or 21, one resident per worker, seed 1477, both intake priorities and both traversals. P is observer 8. Match payments by directed ordinal, retaining an isolated receipt immediately followed by an isolated payment at each intermediate observer. Count P’s receipts from its payer through the closing intake, requiring one payer receipt in each intake.

Every opening gives eleven direct returns via A in one mark, three via A and 0 in two marks, and two via A, 0 and Y in three marks. The other 27 dispatches reach the collector. There are no mixed or unmarked returns. Dating before close subtracts one under ordinary priority alone. The three recorded costs transfer even though the number of returns of each kind can change.

These are deterministic comparisons on two tree layouts. Cross-returns between branches invalidate this elimination. No equality of physical tick durations is used. Handling remains inside the measured intervals. A proper ruler and gravitational delay remain open.

Run `python3 -IBS read.py` for the signed replay and `python3 -IB acquire.py` with the repository environment for both native traversals.
