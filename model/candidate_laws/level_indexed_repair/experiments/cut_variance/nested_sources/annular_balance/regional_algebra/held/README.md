# Do the five questions transfer to new openings?

**Opening 1508 breaks one agreement.** With one unit at 3 and optional units at 4 and 6, the 9–20 door records 20→9, then 9→20. The two payments activate the second depth-3 question. Observer 19 receives its third fresh entry from 6, so answers yes. Observer 6 pays 1 on its first entry, so answers no. The same gate opens on two held preparations. Only this one gives opposite answers. On opening 1507 the first depth-5 gate opens twice and both sides answer no each time. The other three gates never open on either held experiment.

The five questions and their source checksum were fixed before acquiring the 32 endpoint journals. The acquisition uses the ordinary Level 202 clearing, stock 4 and reverse priority. Each of the eight backgrounds at 9, 4 and 6 occurs with both donors, 0 and 3. Checks include neighbor order, complementary copies of every crossing word, normal closing stock and net fresh payments by grant site. [Frozen plan](PLAN.md) · [Held endpoint books](books.json.gz)

| Preparation set | Maximal common cohort classes | Best common coarsening of the two frozen answers with doors | Doors plus every individually agreeing frozen flag | Door classes |
|---|---|---|---|---|
| 1507 | 6 / 9 / 7 | 6 / 9 / 7 | 6 / 9 / 7 | 6 / 9 / 7 |
| 1508 | 13 / 14 / 12 | 12 / 13 / 10 | 12 / 13 / 10 | 12 / 13 / 10 |
| 1507 and 1508 | 19 / 23 / 19 | 18 / 22 / 17 | 18 / 22 / 17 | 18 / 22 / 17 |
| All four openings | 34 / 42 / 37 | 33 / 41 / 35 | 32 / 41 / 35 | 30 / 41 / 33 |

Each triple is for depths 3, 4 and 5. “Best” finds connected components of the two frozen output records (each consists of the door transcripts plus the flags read on its own side). The component label requires the supported comparisons. On the held pair, this strongest deterministic reconciliation carries exactly the information in the shared doors. The four surviving flags all answer false in those 32 clearings. A transferable positive signal from one of them on a new opening remains unestablished. Dropping the flag that disagreed preserves two of the discovery's additional depth-3 classes and both additional depth-5 classes on the four-opening support.

There are also missed facts even where the individual flags agree. At depth 4 of opening 1508, give 9 and 4 one unit apiece and switch the extra unit between 0 and 3. Every crossing word agrees. In the inside cohort observer 2's pages change, and in the outside cohort observer 71's seventh entry receives from 100 or 46, respectively. Even when the eight backgrounds are hidden, the two settings lie in different common components of the cohort journals. No new question was added to capture this distinction. On a new opening the two endpoints can check their literal crossing words; treating an unconfirmed auxiliary flag as a shared answer could give precisely the disagreement above. Actually exchanging local answers would be an additional reporting experiment.

## Can an interior observer recognize the donor before clearance?

The original boundary archive omits both 0 and 3. A sidecar reacquires their fresh pages and starting credit and debit while verifying every enrolled boundary book against the frozen archive in all 32 trials. On every trial the funded observer among 0 and 3 pays on its **first fresh page**, taking its cumulative fresh issues minus receipts to +1. Its receipt credit is still the starting value. The other observer never has a positive prefix. Both are members of each tested interior. Thus each preparation supplies one affirmative local record that identifies the donor when the funded observer's report is available. This argument needs no duration or shared deadline for the other observer to stay silent. A delivery of that report to a third observer would be an additional experiment.

For opening 1507, starting (credit, debit) pairs are (1911, 1914) at 0 and (1927, 1930) at 3. For opening 1508 they are (1910, 1913) and (1925, 1928). Keep the same two bystanders, 4 and 6, and the same total funding, but send the movable unit to 5. On 1508 the two observers write 16 and 18 local entries, respectively, without a single positive prefix. On 1507 the counts are 4 and 0. Giving nobody a fresh unit leaves both journals empty. Run `python3 -ISB sources.py` to check the pages, or `python3 -IB sources.py --native` to reproduce all 36 clearings. [Two source journals and origins](sources.json.gz)

From this directory run `python3 -ISB check.py` for the archive and `python3 -IB acquire.py` for a native reacquisition. Both commands also accept an explicit path to annular_balance. [Per-flag results](results.json) · [Frozen decoder](../read.py)
