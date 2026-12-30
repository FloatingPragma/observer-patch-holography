# When 27 receipts take two different times

**N records two intervals of 27 receipts apiece. Z places the first strictly between 71 and 73 of its own receipts and the second between 134 and 136.** Both occur in one uninterrupted inquiry. Counting every receipt equally at both stations fails a constant relative rate test even with arbitrary positive message delays. [Plan](PLAN.md) · [New books](books.json.gz) · [Native acquisition](acquire.py) · [Independent reader](read.py) · [Lean inequalities](Clock.lean)

## Which events can both observers date? (2a, 2b)

Use the [commissioned opening](../README.md) after payment seven on the 1940 optical route, with the product set aside. Z (33358343) buys 144 inquiry units once. Motor H (33358338) buys 252 three-door turns, each delivering one pilot mark to Z. Withdraw each pilot deposit on receipt. Give N (33358336), W (32670721), P (33363969) and Z 84 visits apiece on successive turns, then 84 on alternate turns. Repeat with the stages exchanged. Cross both service orders with both bounded Level 202 mountings of widths 5 and 6.

N's entire 144-entry inquiry book agrees across all eight trials. It contains 72 receipts. To date a return to Z, take N's receipt from Z immediately before N issues that return. Following the [gravity clock comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/921b576eda4760f79c5da8e733e1d4d9c6f41b06/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/observer_clock/README.md), read the last Z credit before Z sent the payment and the Z credit when the answer arrived. Each pair strictly brackets the **same N event** by paid contacts and local order. Here is the faster stage first with Z–P–W–N service.

| N return number to Z | N credit | Earlier Z credit | Later Z credit |
| ---: | ---: | ---: | ---: |
| 2 | 6 | 11 | 12 |
| 11 | 33 | 83 | 84 |
| 14 | 42 | 117 | 118 |
| 23 | 69 | 252 | 253 |

Subtract opposite ends of the brackets to get the two intervals above. Changing stage order exchanges them. N–W–P–Z gives (70, 74) and (132, 138). No visit number enters these dates. On the earlier 36-unit W, P and Z flights and their withdrawals, N returns 2 and 5 give nine N credits and Z brackets (22, 26) or (23, 25) according to service order. The [eighth H receipt](../BRACKET.md) can lose its ordering against a detection under service reversal. The two N endpoints used here remain bracketed.

## How much can Z count a pilot? (2b)

Test an affine clock family. After $p$ pilot and $s$ science receipts Z reads $pa+s$. After $n$ receipts N reads $nr+d$. Both rates $a,r$ are positive and shared over the trials being compared. Each trial has its own offset $d$. Only N and Z receipt dates are prescribed. All other events must respect each local order and every issue before its matched receipt. No model for the duration of a transfer is imposed.

A lower triple $(n,p,s)$ gives $pa+s < nr+d$ and an upper triple gives the reverse. For instance, Z's latest credit before paying N precedes N's receipt. At the other endpoint N's latest credit before returning a payment precedes Z's receipt. With H off, Z's zero refers to its previous credit from the commissioning sequence. Subtract the bounds on $d$ within each row.

| Trial | Lower | Upper | Necessary inequality |
| --- | --- | --- | --- |
| Z–P–W–N, slow first | (37,169,12) | (3,6,1) | $163a+11 < 34r$ |
| Same trial | (37,169,12) | (72,250,24) | $35r < 81a+12$ |
| Z–P–W–N, fast first | (1,1,0) | (39,90,13) | $38r < 89a+13$ |
| Motor off | (1,0,0) | (18,0,6) | $17r < 6$ |

The first two rows give **$a<23/2951$ on one history**. Combining the first with the third gives **$a<1/132$**. Including the last gives **$a<1/163$**.

These are sharp upper limits on the respective sets. The reader propagates the latest preceding credit of each station along every paid path, including relays through other stations. For each book pair it checks the smallest upper bound on $d$ minus the largest lower bound. A positive gap lets us choose an interior offset. The other events can then be inserted in order between the dated credits since the graph is finite, acyclic and all comparable dated events increase strictly.

At $(a,r)=(0,1/3)$ every offset gap is positive. This endpoint alone gives coincident pilot dates. At $(23/2951,1065/2951)$ the slow-first trial has zero gap. At $(1/132,95/264)$ all 44 motor-on trials have nonnegative gaps. At $(1/163,6/17)$ all 52 trials do. Interpolation of the linear inequalities gives strict feasibility for every intermediate positive pilot weight on each set. For example, **$(a,r)=(1/326,35/102)$ works on all 52**.

This constrains a calibration of paid records on this apparatus. A changing relative rate also remains possible. The test supplies neither proper seconds nor a particle period. To time a free recoil, first fix the clock weights on independent marks, then check the same contacts around release and landing without adjusting those weights.

[Transfer to the gravity fork](FORK.md) fails on each of 48 histories even with separate weights for every payer. Dating only selected pilot marks remains consistent.

Run `python3 -IBS read.py` for all 44 earlier inquiries and eight new ones. Run `python3 -IB acquire.py` in the native environment for byte comparison of the new records. From the repository's Lean directory run `lake env lean -DwarningAsError=true` with the path to [Clock.lean](Clock.lean).
