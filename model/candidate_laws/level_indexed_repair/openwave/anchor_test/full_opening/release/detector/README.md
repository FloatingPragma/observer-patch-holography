# Change only W's next payment

**2a and 2b · OW-03 · whole Level 0 opening 5007.** Worker 35, called W, receives payments alternately from 22 and 28. In this experiment **one payment directly to collection** before release can make the apparent period of a probe answer drop from six receipts to one. Five answers still reveal all six positions. A second comparison shows that no bounded number of recent signed contacts at W and its two payers suffices across the release family. A report from worker 15 distinguishes the two cases.

[Native records](books.json.gz) · [Acquisition](acquire.py) · [Independent replay](read.py) · [A distant intervention](../whole/cost/README.md) · [Earlier six dates](../early/README.md)

## A local change with no payment to another worker

After the occupied opening clears, give one unit at each listed worker in order, clearing after each. Use A or B, and keep a shifted copy with one extra unit at W just before the last grant.

| Setup | Workers in order | Next payment from W | Second bit at 25–30 | Extra issues after the probe |
|---|---|---|---|---:|
| A | 25, 9, 15 | Collection | 110000 | 21 |
| A shifted | 25, 9, W, 15 | 28 | 111111 | 47 |
| B | 25, 15, 2 | Collection | 111111 | 94 |
| B shifted | 25, 15, W, 2 | 28 | 000000 | 96 |

In both unshifted setups W receives from 28 and pays 22. In both shifts the extra unit goes directly to collection. Only W writes the extra issue among the 38 working observers. The final common admission avoids W. **Within each pair** all other setup books agree. The workers have one unit each, the same side serves first and only W's next door differs. Collector totals, W's own history and its past funding differ. The control changes these together. They are observable if included in the comparison.

Release n units at 0 and n at 1 together, with n equal to 96 or 102. In the free run W receives n singles alternating 22, 28, starting at 22. Its own outgoing order reveals the shift. The release takes $70n$ total issues over the 38 workers in every arm. W returns to its starting door, as do all other workers.

On a fresh copy for each t from 25 to 42, add three at W at the end of the intake containing receipt t, counting from release. The next five receipts each give one if they share their intake, zero otherwise. An issue closes a run of receipts. The table records the bit for the **second** of these receipts as t varies. All entries repeat on 31–36 and 37–42. The final column counts issues over the whole treated run minus the free total. It is independent of t. The extra work thus depends on preparation and detector setting even at identical pulse amount. No energy per issue is assumed.

### What survives a change of reader?

| Setup | t = 25 | 26 | 27 | 28 | 29 | 30 |
|---|---|---|---|---|---|---|
| A | 01100 | 01100 | 00011 | 00110 | 00011 | 00110 |
| A shifted | 01100 | 11000 | 11000 | 01100 | 01100 | 01100 |
| B | 11000 | 01100 | 01100 | 01100 | 01101 | 11000 |
| B shifted | 00110 | 00000 | 00000 | 00000 | 00001 | 00011 |

These rows have least period six. All 24 cyclic positions are distinct when W may wait zero through five further receipts before the intervention. In particular, the identical second-bit answers on shifted A and unshifted B conceal very different work bills. Conversely W's **entire** local setup and free contacts are identical on A and B at a fixed shift, amount and priority. A reader of W alone cannot predict all these answers without extra information.

**A measurement on free copies.** At each payment to W ask its sender whether the four preceding signed entries, oldest first, are IIRR or IRIR, where I denotes any issue and R any receipt. Either word gives one. Match the reports by directed payment number and read them in W's receipt order. On 25–30 the four rows give **000010, 100110, 011110, 000110** respectively. Each six-bit report ending at a receipt t from 25 through 42 identifies both the setup and the phase, hence the response to a grant at t. The reader was selected after acquisition. The payments themselves do not transmit these bits.

This is also a control on the [seven-contact rule](../early/PAYERS.md) for the earlier twelve bids. Applied unchanged here that rule gives 001110, 100001, 000010 and **000000**. It loses phase on shifted B. On A it reproduces a one-place left rotation of the earlier bid 10's free report. A comparison below shows where a prediction from that match fails.

## One report from 15 resolves arbitrarily long matches

On one copy use A and on another pay just 25 and 10 successively before release. Call the latter C. Let $n=96+6q$ for a nonnegative integer q, with n units at each donor. Compare the following two events on W's own clock.

| Setup | Cut after W receipt | Last payer | Next five bits after three at W | Extra issues | At 15 |
|---|---:|---:|---|---:|---|
| A | $40+6q$ | 28 | 00110 | 21 | RII |
| C | $41+6q$ | 28 | 00011 | 20 | III |

Only the **third** new bit is needed to distinguish these predictions. To define the histories available at that event, take W's book through its marked receipt. At each of 22 and 28 stop at the issue matched to its latest payment received by W. Match by ordinal on each directed link. Read each suffix with issue or receipt and the peer, maintaining order. Do not include absolute indices, funding labels or earlier setup records. At each worker the two trailing words agree for exactly the lengths below.

| Worker | Matching signed contacts |
|---|---:|
| W | $79+12q$ |
| 22 | $98+18q$ |
| 28 | $76+18q$ |

At W the shorter book starts there. At 22 and 28 the preceding entries differ. At 28 find the latest receipt from 15 before its specified issue to W. At 15 take the three signs ending at its corresponding issue. **Was the first of the three a receipt?** Yes predicts company at W's third new receipt, no predicts a single. Both paths place the report in the causal past. As with the free reader, access requires comparing books. No new message channel is assumed.

### Why the ambiguity persists

Use the [two cuts of the earlier extension proof](../early/README.md#one-question-at-w). After 82 and 96 half-services the next side and all next doors coincide. All holdings except the donors' coincide. Each donor has spent six net units and pays three at every sending opportunity through the second cut. These facts are checked separately for A and C under both priorities. They imply that six extra initial units at each donor insert a block between the cuts and otherwise preserve the entire suffix. The selected receipt is later than the block in both preparations. It advances by six, so the pulse after that receipt has exactly the same continuation. This is an induction on legal service, with no conversion of a service count to duration.

The prefixes used for comparison end after the inserted block on every one of the four books. Inserting the block on both ends of each directed link adds equal numbers of matching issues and receipts before each selected event. Thus the ordinal matches still pick out the same events in the old suffix. More explicitly, let L be the word between the two proof cuts on a book, S the part from the first cut through its selected event. The reader checks $LS=SV$ for a word V of length 12, 18, 18 or 24 at W, 22, 28 or 15 respectively. It follows that $L^q S=SV^q$. The two preparations give **the same V** at each of W, 22 and 28, so the common suffixes extend by the indicated amounts. At 15 each V ends with that preparation's own three signs. Therefore the bit at 15 continues to distinguish them.

For any fixed suffix budget at those three workers one can choose q large enough in the mathematical family to defeat it. The executable claim is for representable sizes. An observer retaining the original bid, absolute count, earlier report, arrival times or another worker's book has a different problem. This argument excludes a particular local reader. It does not require an infinite memory at any observer.

## Evidence and interpretation

The detector pairs were selected in an independent service exploration at n equal to 96 in ordinary priority. The second-bit words, six-position test, price predictions and free payers were fixed before collecting the 304 native programs. Later dates, 102 and reversed priority were held out from the selection. After the initial comparison the longer trials were fixed for n equal to 108 and 120. These add sixteen programs. All forecasts passed under both traversals. The C records at 96 and 102 come from the [earlier free](../whole/books.json.gz) and [intervention](../early/books.json.gz) archives. At 102 the extension comparison checks the free prefixes. Its shifted pulse dates 46 and 47 follow by induction. The direct longer pulse measurements are at 108 and 120.

Run **python3 -IBS read.py** here. With native dependencies run **python3 -IB acquire.py** to compare all 320 programs under both traversal orders against the archive. Equal traversals are stored once.

The five answers provide a [six-position energy test](../../../../../openRSI/phase_marks/SIX_GAPS.md) if implemented by common physical instruments on a closed autonomous device. A preparation-dependent counter also fits the data. The work difference after the grant is a response to the diagnostic. Interpreting it as the energy already present before the grant needs an independent energy comparison. In particular [the reset test](../../../../../openRSI/phase_marks/RESET_COST.md) requires calibrated operations and an energy meter.
