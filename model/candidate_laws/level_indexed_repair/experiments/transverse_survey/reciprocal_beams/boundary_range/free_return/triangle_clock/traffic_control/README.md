# Three neighbours can account for an observer’s receipt clock

On held opening 1503, observer 47’s 49th grant gave **two receipts at 13 and four at 47** on both placements 1 and 10. Observer 51 recorded **one receipt on placement 1 and four on placement 10**. Its neighbours 30, 76 and 72 could predict which count it would reveal. They used only the number of incoming payments from outside their four-home region and their own starting and ending door settings. They withheld 51’s whole book and all counts across its three links. The other two clock totals alone cannot distinguish those two histories. [Comparison and controls](star-readings.json) · [Enrolment](PLAN.md)

| 1503, grant 49 | Receipts from outside at the three neighbours | Corrections from their three door settings | Predicted and recorded at 51 |
|---|---:|---:|---:|
| Placement 1 | 2 | +1, −1, 0 | 1 |
| Placement 10 | 6 | +2, −1, +1 | 4 |

## What three neighbours measure

Take a working home h and its three neighbours, with no links between the neighbours. Each neighbour u can tell how far its next paying door has turned since the opening. For its outgoing door toward h, define δᵤ as three times the number paid through this door minus the total number u paid. A complete turn contributes zero. Only the initial and final positions of the three-door cycle are needed to calculate δᵤ, even after many turns. Each value is between −2 and 2.

Let X be the number of payments arriving at the neighbours across the six exterior contacts, N the number of grants admitted to the four homes, and C the receipts at h. The total paid by the neighbours equals X plus all issues at h plus the grants at the neighbours, after allowing for any retained stock. Summing the three door discrepancies therefore gives

**2C = X + Σδᵤ + N − Δstock.**

Here Δstock is the change in the combined spendable stock of the four homes. On the cleared windows it is zero. Funding outside the region may change arbitrarily. If the four homes receive no grant, the neighbours predict C exactly. If h also reports its receipts, together they measure the region’s net funding. This proof only uses matched local issues, receipts and start and end records. [Finite identity](Traffic.lean)

All **5,120** ordinary single flights produced the predicted counts at each of 13, 47 and 51 on the sixteen placements of five bounded Level 202 openings. At 51, omitting the three door corrections fails on **658 of 1,024** held flights on opening 1503. In the first switched-donor block, 13 admitted 64 units. The neighbours of 51 recorded 167 exterior receipts and corrections of +1, +1 and +1. They predicted all 85 receipts at 51. The reversed funding order and all eight 64-grant blocks pass. The phase at a neighbour is a local door record. Only exterior edge counts are exchanged. [Bilateral reader](stars.py) · [Original switched-donor books](../switch-books.json.gz)

A second control put 8, 64 and 512 new units at each of twelve homes on all sixteen source placements of openings 1501 and 1502. All **1,152** comparisons recovered the funded region at each clock. With N grants at 30 the recovered triple, in owner order 13, 47, 51, was (0,N,N). With grants at 51 it was (0,0,N). The three regions record (N,0,0) for grants at 4, 13 or 24. Identifying which of those three homes was funded requires another record. [Source menus and paired contact checks](../resistance/README.md)

## A separate prediction using the two other clocks

A second method predicts 51’s hidden receipts from the counters at 13 and 47 and changes of door phase across the working roster. It requires no knowledge of how grants were split between those two donors. Use the previously calculated incoming-work potentials of 13, 47 and 51 on the measured contacts, with zero value at the absorbing outlet. Take the linear combination W for the score C₅₁−aC₁₃−bC₄₇, choosing a≈−0.0832422 and b≈0.8219261 to make W(13)=W(47)=0. The coefficients are rational numbers obtained from the stored, rounded calibration. [Exact coefficients and readings](readings.json) · [Calibration inputs](../potentials.json.gz)

If a payment goes from u to v, let ξ equal the score of receiving at v plus W(v)−W(u). Let rᵤ be the sum of ξ over u’s three possible doors. Around each complete turn, ξ−rᵤ/3 sums to zero. Its total over a window is therefore a difference of functions of each payer’s initial and final door position. Summing the potential drops along each cleared payment leaves the value of W at its donor. For donations from 13 or 47 this vanishes exactly. The neglected mean per hop is at most 1.156×10⁻¹² credit with these calibrated potentials. The reader verifies this bound at every working home and multiplies by a conservative upper bound on the number of payments. In the full single-flight and switched-donor books, 51’s three neighbours report only the parities of their receipts from 51. Those three bits recover its final door phase without opening its journal.

This prediction also returned the correct integer on all 5,120 flights, all eight source-switch blocks, and both uninterrupted 256-grant totals of 372 receipts. The linear combination of the two clocks without the phase correction got 1,741 single flights right. Conversely, funding 51 adds W(51)≈0.858933 receipt per grant to the prediction residual. It recovered the exact dose on all 96 such controls. The largest certified numerical uncertainty on the 288 single-donor controls involving 13, 47 and 51 was below 0.000000753 credit. A source outside those three can contribute its own W value. [Cold forecast and source controls](read.py)

**What this closes.** The named observers can account for changes in this receipt clock when funding moves. On a cleared four-home region, a nonzero value of 2C−X−Σδᵤ with verified zero internal admission would falsify the local traffic account. Its exact success leaves no independent timing residual in this particular comparison. Identifying a redshift still requires a clock comparison calibrated independently of these same payments, or an implication to a held light or free-motion reading. The register accounting alone puts no bound on that physical effect.

Run `python3 -ISB stars.py` and `python3 -ISB read.py` for the standard-library replays. They reuse the deposited bilateral words and the previously verified source panel. Compile `Traffic.lean` under the repository’s Lean environment.
