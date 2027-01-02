# Can a clock ignore what the other observer reports?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** B receives ten payments, S eleven. On two preparations each keeps exactly the same ordinary record of who paid whom, in the same local order. Give each reader any increasing list of dates based on its own ordinary book. Even letting each change its rate and starting date on the second preparation cannot make the two lists respect the measured order. **One bit from S at B's fourth receipt suffices** on this menu.

This result concerns labelling shared events. Proper time, signal speed, gravity and the final law remain open.

[First forecast](PLAN.md) · [Transfer forecast](TRANSFER.md) · [Timing proof](PROOF.md) · [Record check](verify.py)

## What the two observers read

Use the [earlier source menu](../README.md). Place one unit at A (7) or C (…788037) and pay the pulse of three units at 2. Both openings cost five on the [independent purchase](../../../../README.md). Neither reader receives an external grant. Register B (25) and S (…788060) as peers. Their ordinary books give the local issues and receipts on each door. On a receipt each also reads the highest receipt number of the other that has reached it through payments. Count from formation. Give the readers the end of the experiment and omit the laboratory cuts.

On the first trial give W (…788144) two units singly, then 25 together. Give one unit at 4 and then one at 12. Let each purchase clear. B's fourth receipt reports S credit one on A and zero on C. At its fourth receipt S reports B credit five or two. Either early reading distinguishes the preparations. Here are all the reports.

| Opening | S credits at B | B credits at S |
|---|---|---|
| A | 0 0 0 1 1 3 6 10 10 10 | 2 2 2 5 5 5 6 7 7 7 10 |
| C | 0 0 0 0 4 4 6 8 11 11 | 2 2 2 2 2 2 5 5 7 8 8 |

Write $B_i<S_j$ when S has learned at least $i$ at receipt $j$. For example, on A the 5 on S's fourth receipt shows $B_5<S_4$. On C the 4 on B's fifth receipt shows $S_4<B_5$. All arrows used here come from positive reports. A missing report alone leaves the order open.

| Opening | Measured order |
|---|---|
| A | $B_5<S_4<S_{10}<B_8<B_9<B_{10}<S_{11}$ |
| C | $S_4<B_5<B_8<S_{10}<S_{11}<B_9<B_{10}$ |

Between the two preparations B's complete 19 ordinary entries match byte for byte. So do S's 22 entries. The reports above differ. Align the two copies using B's proposed dates. Then the dates of S receipts 4, 10 and 11 would have to move down, up and down again to get from A to C. A change of rate and origin can change the direction of the shift only once.

## What changes the answer?

The [first acquisition](acquire.py) also pays 12 before 4, or both together. The payments summed over both grants have exactly the same directed multiplicities under all three choices, within each preparation.

| Funding | Payments on A | Payments on C | Changes in the sign of the required shift |
|---|---:|---:|---:|
| 4 then 12 | 8 then 18 | 14 then 8 | 2 |
| 12 then 4 | 20 then 6 | 16 then 6 | 1 |
| Both together | 26 | 22 | 1 |

In the last two rows the last two reports at B on C become 8 and 8. Every other report stays fixed. The path from S's eleventh receipt to B's ninth disappears. In these controls a change of rate and origin suffices. B's own last two incoming doors also change order between funding choices. The next comparison removes this distinction.

## Keep the service running

The [second acquisition](live.py) pays W 28 units, then adds a unit at 4 and one at 12 **while the repair still has payments to make**. The first grant at 4 has three alternative triggers. In every case the second grant at 12 follows B's ninth receipt.

| Trigger for 4 | S credit at B receipts 9 and 10 on C | Common shapes with separate rates and origins |
|---|---|---|
| Receipt 8 at …788107 | 11 and 11 | Impossible |
| Receipt 3 at …788122 | 11 and 11 | Impossible |
| Receipt 8 at B | 8 and 8 | Possible |

The controller gives the unit immediately after the intake reaching the threshold. On each copy it checks that the specified credit was hit exactly and that a payment remained due before funding. This last check is a service audit. Only the receipt threshold controls the grant. The controller reads one home and funds another. The proof uses no causal edge or duration from that intervention.

Start with zero through five single grants at W, cleared separately. Give the balance through 28 together. B and S received no payments during these preliminary grants. All the indicated receipts lie in the subsequent uninterrupted run. Both openings, all three triggers and all six starts gave **36 histories at each width**. Each reproduced the predicted reports, with no missed trigger. Each gave B and S the very same ordinary books as the first forward trial, even under the early control. Counting from the first grant at W through the final clearance, every directed count agrees with the earlier calibrated single-step calculation. The total is 420 payments on A and 452 on C.

The two later triggers were chosen on a width-ten search. Those trials with no preliminary singles are repeats. The changed starts test transfer within the same menu. Other launches and other readers can give different comparisons. The laboratory still supplies the opening, funding rule and reader registration. The result removes the clearance waits inside the measured intervals. It does not show that autonomous traffic would select those grants.

## How much information makes the dates consistent?

Use the first forward trial as calibration. Keep the two rows of S credits at B in the first table. Call the selected row $m$. Let S use labels $11j$ and B use $11m_i+i$ at receipt $i$. B can use the first three labels immediately because the rows agree there. On its fourth receipt B asks whether a positive S credit has arrived. Yes selects A, no selects C. Keep that row through the end. S never needs this bit.

For the calibration records a report $m_i$ puts $B_i$ strictly after $S_{m_i}$ when positive and before $S_{m_i+1}$ if present. A report of $i$ at $S_j$ implies $m_i<j$ by acyclicity. The factor 11 just leaves room for ten B dates. It is an arbitrary choice of units. The [check](verify.py) applies the frozen labels to all the controls and live trials, without reading any further reports to set the dates. Zero peer bits cannot suffice for the forward pair even with freely recalibrated rates and origins. Thus one binary reading is minimal **for assigning compatible dates from these undivided ordinary books**, with the stated calibration.

The same bit alone cannot predict whether S credit 11 reaches B on the ninth receipt on C. The funding trigger matters. Both C histories respect the selected labels. This distinguishes a clock consistent with the orders from a device that predicts every link.

## Replay

Run `python -IBS verify.py` here. With native dependencies run `python -IB acquire.py` and `python -IB live.py`. Both run the bounded service at collar widths 14 and 16 and reverse traversal on the second during the W grants and follow-ups. The signed records and reports agree byte for byte between widths. SHA-256 values refer to uncompressed JSON.

* [Cleared grants](books.json.gz) · `977edeb743cb69635027d29182745175f004d4ae9a2d5786ebcbe71f6d360ccb`
* [Live grants](live.json.gz) · `61a805dfcbabd05ce596d50582b6317fea52f9c7e1e3487857b000afc5ca2ddd`
