# Can H predict a second rhythm from the cost of a job at P?

**2a and 2b · Level-indexed repair v0.1 · Two bounded Level 202 placements.** One free release gives H both rhythms in a single notebook. H counts its own receipts from P and records the P credit delivered on each. One calibration on branch X predicts a saving of **eight fresh grants** at P for a fixed test on T. In reverse, the saving predicts a T reply every **three P contacts**. The reported round trip takes **two contacts**. A second donor breaks the frequency prediction unless its contribution is counted.

[New prices and P–H reports](prices.json.gz) · [Native acquisition](acquire.py) · [Independent replay](check.py) · [Earlier matched books](../two_returns/coprime/books.json.gz)

## What H can read

Use both [original P, H, S, X, T placements and T hands](../two_returns/coprime/README.md#preparation-and-predictions). Each P turn supplies one payment to H and one to each branch, P–S–X and P–T. P and H start with 321 units each. S, X and T start with one each. Allow ordinary service to settlement. Register P with H. Both traversal orders reproduce the original payment books.

Let $c_j$ be the P credit H learns on its $j$th receipt from P. Then $c_{j+1}-c_j-1$ counts payments back to P from the two branches. The one subtracted payment comes from H. Over contacts 17–89, split the first 24 differences by the [proper-divisor test](../two_returns/coprime/README.md#recovering-the-rhythms-without-giving-the-reader-their-periods). The two recovered binary words have periods eight and three. They reproduce all 48 later differences on each release. P's actual incoming doors confirm all **576** branch bits, including the first 24 pairs per release. H needs the shorter-period assumption to separate the sum.

## A purchase independent of the clocks

On separate copies after P's 16th completed intake, give a terminal 24 units, let its branch spend all excess and prevent outside replies. P then makes 360 payments with all recipients held. Add one fresh unit only when P cannot pay. Compare with zero dose. Define $w$ as the number of fresh grants saved **per added unit** at the terminal. The 24-unit block restores the doors. This price uses no time or report reading.

| Width | Initial T hand | Zero-dose bill | Bill after X | Bill after T | First T reply visible at H from contact 18 |
|---|---:|---:|---:|---:|---:|
| 5 | 0 | 60 | 57 | 52 | 20 |
| 5 | 1 | 61 | 58 | 53 | 19 |
| 7 | 0 | 61 | 58 | 53 | 18 |
| 7 | 1 | 60 | 57 | 52 | 20 |

**Why this comparison works.** For a chain of $d$ stations let $a_i$ count complete turns at station $i$ over a block restoring stocks and doors. Only chain neighbours pay back. With $n$ inputs at station one per contact over $k$ contacts set $a_0=nk$ and $a_{d+1}=0$. Each turn pays each neighbour once. Balance gives $3a_i=a_{i-1}+a_{i+1}$. Thus $nk=D_d a_d$, where $D_0=1$, $D_1=3$ and $D_{j+1}=3D_j-D_{j-1}$. In the isolated purchase reverse the inputs, $a_0=0$ and $a_{d+1}=24$. The same recurrence gives $24=D_d a_1$. Each of the $a_1$ returns saves one grant. Hence terminal turns per contact equal $nw$. The argument concerns complete blocks. Seeing one report per terminal turn requires a separate check.

**Prediction.** On the matched X–H registration, nine reports at H in 72 contacts are spaced eight apart. With $w_X=3/24$ this calibrates one report per terminal turn. T has one station and takes one input, so expect $1/3$ report per contact and $24/3=8$ grants saved. The held 24-unit T bill agrees. Two shorter T bills for doses one and two fix the phase. If neither saves a grant, the third payment reaches P. Otherwise the first dose saving one gives that position. H sees the reply one contact later. All **96** predicted T dates agree over the four releases. Changing the initial T hand moves every date while keeping the 24-unit saving fixed. This is a retrospective comparison on known geometries.

**Travel.** For each T reply in intake $j$, P's receipt carries T credit $j$. There T had learned P credit $c_j$. At that credit P knew H through contact $j-1$. The reply reaches H's P count on contact $j+1$. The replay joins the P–T and P–H registrations by their identical ordinary books. All 96 spans are two contacts but take two, three or four of H's total receipts. X's extra relay gives three contacts on all 36 X reports. The two rhythms are visible together at H. The separate registrations verify their routes.

## Limits

Moving the same 24 units inward from X to S saves **nine** grants instead of three. On the [two-input control](../two_returns/susceptibility/README.md) both terminal prices are $1/8$, while the branch with two donors repeats every four contacts. Thus the purchase measures a marginal response to funding at a specified endpoint. Its match to a rate depends on the input count. The finite donors drive both rhythms. Independent excitation energy, proper time and the division of travel from waiting remain open.

Run `python3 -IBS check.py` here to replay the books and control. With the [native dependencies](../two_returns/README.md#replay), run `python3 -IBu acquire.py` to reproduce the archive.
