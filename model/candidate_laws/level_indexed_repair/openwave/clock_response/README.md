# What keeps the eight-payment response going?

**2a and 2b · Two bounded Level 202 placements.** P pays S and records whether S pays back. H records a numbered reply from X through S and P. When P is well funded, the reply repeats eight P deposits later. **At each of two identified replies S and X have spent their last spare unit.** The same two stations cannot send another payment until more arrives. The measured response depends on its supply even when P uses only its opening funds.

When the supply thins, the two placements differ in a way that the steady rhythm hides. At P 1728332 a reply can come after seven deposits, before the eighth. At P 662994 the eighth is necessary. The records include **162 early returns** at the second placement. This is a retrospective comparison of [170 archived releases](DESIGN.md), including the cases where the [earlier anonymous reader](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/blind/README.md) missed a phase.

## Which reply?

Use the [disturbed openings](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/disturbed/README.md), their short commands, and all three panels of the long command. P, H and D start with 321 units each. S, X, F and Y start with one each. The grants to S and X end at 22. Any extra issues at P occur at 48. Both stops use the corresponding observer's count in the original protocol. The fast branch can keep receiving grants. Only P and X pay S. Only S pays X.

On H's receipts 81–96 **from P**, take each strict increase of the reported X number. There are two. If H sees it on P payment q, inspect the intake at P just after P has paid H q−1 times. Include the extra payments to H in that count. P received from S at this intake and forwarded the report at its next payment to H. Match S's issue by ordinal and match the preceding X issue to the X number at H. At these two cuts X paid S immediately after receiving that numbered deposit. S then received from X and P, paid one to P and one to the collector, and faced X again. At both cuts the numbers received plus the earlier grants equal the numbers issued at each of S and X. All four assertions use the books and the supplied opening, with no duration assigned to service.

| Placement | P, H, S, X | P's S bit from one reply through the next, both included |
|---|---|---|
| A | 662994, 662999, 662829, 662830 | 100100101 |
| B | 1728332, 1728345, 1728335, 1728330 | 101001001 |

Each bit answers whether a particular intake contains an S payment. The X number increases by three between the replies. The bits change six times on both placements. On A30, H's two counts are 86 and 94 at A, 85 and 93 at B.

## Why the eighth deposit matters

Count P's subsequent deposits **to S** from the first cut. Allow arbitrary gaps, at most one deposit per ordinary opportunity, with the same two lanes and no other grants at S or X. This is the actual input domain after the cut. S pays all its excess because it receives at most two units at once. X pays at most one. Starting with the observed hands, S's repeating destinations are X, collector, P on A and X, P, collector on B. X's next three payments are to the collector twice and S once.

Consequently deposits 1, 4 and 7 send units to X. Its first two payments leave the pair. After deposit 7, X pays S on the next opportunity.

* **With deposit 8 alongside X**, S pays both remaining doors. P receives after deposit 8.
* **With X alone**, S pays its next door. On A this is the collector. P gets paid only when deposit 8 comes. On B this is P. Deposit 8 then pays the collector.

After eight inputs the hands and spare holdings match the start, however many gaps intervened. If input ceases after seven, X's last payment takes place anyway. This proves the entire response by induction. Silence from the initial cut keeps both stations quiet. The gap here means a missing deposit when X pays. S recognizes it from an issue immediately after X's receipt, with no P receipt between. P can test the consequence entirely on its own book.

## Through settlement

For every S receipt at P, count the P deposits to S since the first cut. The table gives counts of those receipts, grouped by deposit number within blocks of eight. Include every final partial block.

| Placement | Histories | Complete blocks | Deposit 2 | 3 | 5 | 6 | 7 | 8 | S receipts |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 80 | 2,833 | 0 | 2,878 | 0 | 2,847 | 0 | 2,833 | 8,558 |
| B | 90 | 3,169 | 3,227 | 0 | 3,191 | 0 | 162 | 3,010 | 9,590 |

Every history contains a gap of the specified kind. S detects 148 on A and 162 on B. All 162 on B give the early return, 159 with deposit 8 later and three ending at seven. All eight A histories ending at seven lack the third return in that final block. For example, on B's A30 the late S receipts include deposits 274, 277, **279**, 282. The steady pattern would place the third at 280. At A those last four numbers are 275, 278, 280, 283. The total numbers of further deposits are 283 and 284 respectively.

## The smallest record needed to predict the answer

Ask a deterministic device for the S payment bit at each opportunity given the binary stream of P deposits to S. This is a local response calculation. The opportunity list, including blanks, is supplied for this question. Observers need no such list to compare the actual deposit numbers above.

On A it suffices to retain the number of deposits modulo eight. On B split position seven according to whether X has paid back. All eight ordinary positions are necessary. Eight consecutive deposits give the eight rotations of the response, all different. At B the extra position after seven and a gap gives **00100100** on eight deposits, distinct from all rotations of 01001001. So the exact minimum is **eight versus nine positions** for this input and output. A fit to uninterrupted deposits alone would miss this distinction.

Changing the local service limit from three to one while keeping the same doors and input gives 0010010010010010 and 0100100100100100 on sixteen deposits. The ordinary answers repeat 00100101 and 01001001 respectively. This is a changed branch rule under the same supplied inputs. Starting X one door earlier under the original rule changes both answers too. Deleting an isolated positive bit in the measured cycle drops six switches to four, a detector check only.

## What this tests about a material clock

The [official criterion and sources](DESIGN.md) concern a self-starting, frequency-rigid reading at the rest frequency. The eight-deposit pattern is a driven response. A [separate energy test](ENERGY.md) shows why a closed quantum predictor charged only the proposed rest energy cannot give even these nine binary answers with certainty over one proposed rest period. The test allows any positive intervals between the readings. Identifying an undriven phase of an independently weighed excitation remains open. These results apply to this pair and this reader. They leave room for a different physical phase read with an independent reference.

Run `python3 -IBS check.py` here with Python 3.10 or later. The [reader](check.py) checks the compressed archive digests, compares the four original books and enumerates all reachable local transitions under both inputs. It uses only the standard library. The original studies carry the complete settlement replays. This comparison uses the existing acquisitions.
