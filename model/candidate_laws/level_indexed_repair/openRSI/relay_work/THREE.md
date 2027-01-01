# Eight early receipts predict a distant return pattern

**2a and 2b · Bounded Level 202, seed 1486.** One sponsor and two workers use their own records to predict whether the other sponsor will receive eight payments singly or in pairs. They can do it **without knowing which sponsor started**. Eight specified receipts suffice. Every fixed choice of seven from the same 100 candidates leaves a pair of preparations with different answers. A rule fixed on one arm at threshold 48 predicted the answer on all 648 further releases at 51, including the opposite arm.

[Earlier comparison](COMPARISON.md) · [New records](mixed.json.gz) · [Repeat the experiment](mixed.py) · [Verify minimality and the prediction](three.py)

## The three readers

Use the [same preparations and turn counts](README.md#what-the-observers-do). Start either sponsor, put one unit at either member of the chosen pair and vary four starting doors independently. H and F each count a turn for three payments issued. A and W form the source pair. Grant five units to W when its own intake first takes its receipt count to at least the chosen threshold. F counts returns on turns 141–156 and counts starts $U$ of consecutive runs using turn 140 as predecessor.

| Source pair | H | F | A | W | Partner of W | Other customer of the far relay |
|---|---:|---:|---:|---:|---:|---:|
| 21, 38 | 19 | 40 | 21 | 38 | 3 | 10 |
| 10, 3 | 40 | 19 | 10 | 3 | 38 | 21 |

Here is the rule. Each number in the middle column counts **receipts at that reader** starting at one. The issue count in the last column is cumulative at that receipt.

| Reader | Receipts used | Measurements retained at each |
|---|---|---|
| H | 2, 5, 6 | Own issues and latest carried count from F |
| W | 3, 4, 5 | Own issues and latest carried count from its partner |
| A | 5, 6 | Own issues |

As in the [earlier experiment](COMPARISON.md#the-experiment), read H and F on a registration of 40 and 19 and W on a registration of 38 and 3. The two matched repetitions have identical signed books, grant position and worker purchase. A mark is the latest partner credit that has actually reached the reader. It can lag behind the partner's own count. The comparison needs records from the two registrations. It assumes no simultaneous reading.

**Calibration.** Take only the 324 previous releases with 21 and 38 as source pair, ordinary receipt priority and threshold 48. List each of the eight-receipt readings above with the corresponding $U$. There are 255 distinct lists. No list gives two answers. To predict another release, look up its list. A missing key or the opposite start count would fail the test. The reader is given the role of each participant. It takes no door setting, priority, initial placement, grant position or starting sponsor as input.

## A new grant threshold and reversed priorities

Change the threshold to **51**. Change the initial doors of 19 and 40 from 0 and 1 to 2 and 0. Reverse the ordinary priority at 3 and 10 and move the first payer to the end at 8 and 23. Use ordinary priority elsewhere. These changes test the same local service law. The two sponsors still use every door once in each full turn.

Before the new acquisition the prediction was that all 255 lists would recur, every return count would be eight and each arm would give 132 cases with four starts and 192 with eight. The [new acquisition](mixed.py) uses both orders of engine traversal, both registrations and 324 settings per arm. The [reader](three.py) checks every measured list against the earlier table, including the 324 opposite-arm releases.

| Pair at threshold 51 | Four starts | Eight starts | Missing lists | Incorrect predictions |
|---|---:|---:|---:|---:|
| 21, 38 | 132 | 192 | 0 | 0 |
| 10, 3 | 132 | 192 | 0 | 0 |

All 255 occurred. In a separate check the payment rule reproduces the full books, carried reports, worker cut and purchase. Reversing priority changes how the reader encounters arrivals inside an intake. A sponsor completing a whole turn still pays each of its doors once. These trials share the apparatus and are an exhaustive comparison on the named menu. They establish no independence of random samples or universal law of frequency.

## Which information is essential?

Use all 1,296 histories at 48, including both original priorities. Compare the first twenty receipts at each of H, F, W, A and the other customer of the far relay. At H, F and W keep the issue count and the carried partner count together. At A and the other customer keep only the issue count. This gives exactly 100 candidate readings. The check verifies that all are reached before the grant.

* Keeping the two sponsors and W but no starting order leaves three groups with different answers among 376 groups. Adding the single bit telling whether H started gives 380 groups with no conflicts. If the pair, priority and start are known, the first four receipts each at H, F and W suffice. The first three leave four conflicts. This uses the actual number of issues before each receipt, information absent from the [common prefix comparison](COMPARISON.md#a-sharp-limit-for-equal-prefix-lengths).
* H, W and A give 356 groups with no conflicts, without any of that preparation information. Removing H, W or A leaves respectively 14, 15 or 3 groups with competing answers. Keeping just the eight indicated receipts still gives 329 groups with no conflicts. Different preparations within a group may disagree on further observations.

**Why seven cannot suffice.** Keeping all 100 positions gives 402 different lists. For each pair with different $U$, take the set of positions at which it differs. A proposed fixed selection predicts $U$ on this menu exactly when it intersects every such set. Necessity follows by comparing the two indistinguishable lists. Sufficiency follows because only equal answers can then share a selected list.

There are 14,818 distinct difference sets. Remove supersets to leave 166 minimal ones. The [finite check](three.py) takes a remaining set and branches over every position it contains. On each branch discard all sets containing the chosen position. If none remain, that selection suffices. If the budget is exhausted while any set remains, the branch fails. Every solution must take one branch, and no branch with a budget of seven succeeds. The indicated eight hit all sets. This proves minimality for fixed selections of these receipt readings, with unrestricted decoding. A comparison with adaptive selections, different instruments or differently bundled readings is a separate question.

## When can the readings be compared?

Trace ordered paths from the selected receipts to W. After each selected entry, follow subsequent local entries and match each outgoing payment to its incoming entry. Find W's first receipt reached from all eight. This calculation can visit any of the eight workers. It models possible paths for the records. It does not insert payloads or give W the contents of the pooled table.

| Threshold | Receipt 8 | 9 | 10 | 11 | 12 | 13 |
|---|---:|---:|---:|---:|---:|---:|
| 48 | 64 | 318 | 398 | 304 | 182 | 30 |
| 51 | 54 | 166 | 170 | 176 | 72 | 10 |

All eight readings precede the intervention by at least 35 of W's receipt ticks on the first menu and 38 on the second. The inference concerns agreement under a specified intervention. It fixes no duration per tick and assumes a continuing drive. The grant control in [the earlier comparison](COMPARISON.md#change-the-intervention) still rules out an interpretation independent of that operation.

## Why moving the threshold works

There is a [finite proof](three.py) for these openings, the same starting order protocol and five extra grants. Keep the original pair geometry, let the two sponsors start on any doors and allow any fixed receipt priorities. Write $m=6+3n+j$ for $j=0,1,2$. For **any threshold $m\ge14$**, take sixteen turns beginning at a far turn $t\ge22+4n$, including the predecessor in the comparison. Assume service through F's **issue** of triple $t+16$, room for the receipts and at least $3(t+16)$ extra units per sponsor. This closes the last measured bit. Even if H starts, it has issued only $t+16$ triples at that cut. No reply to F's final triple is used. Then the eight readings predict $U$ by the **1,296-case** table at 48, which has 329 distinct readings. The smaller 255-entry calibration was sufficient on the specific new test at 51.

1. As in the [three-threshold proof](WINDOWS.md#why-three-thresholds-settle-the-calculation), follow the six other holdings and next doors at the end of each reply service. Both sponsors can pay every turn without relying on receipts. For each of the 1,296 cases, within the first ten far turns there is a boundary with at most five receipts at W where the same data recur four turns later with three more receipts. Thus increasing any threshold of at least six by three moves that intake four turns later with the same data.
2. Intervene at each representative threshold 6, 7 and 8. In at most seven further turns the data reach a four-turn repeat. The latest boundaries before the repeating outputs are respectively turns 18, 18 and 20. Every cycle has two returns and the same number of starts per four turns as the later comparison at 48. The calculation compares all three representatives in every case. Including $t-1$ in the repeated portion gives the stated bound. Threshold 14 leaves the eight early readings unaffected because their paths have reached W by its receipt 13. The proof relates finite runs with adequate funding.
3. Permuting contacts within an intake cannot change the number of payments or the next door. At the end of the intake the largest carried value from each reader is independent of arrival order. The receiver's own credit has advanced by the number received. This proves invariance of outgoing marks by induction across services, since no issue intervenes inside an intake. H has one incoming door. A uses only issue counts. W sees two possible payers, so either local order is represented by one of the two original priorities. The sponsor door only changes the position of a payment in a complete triple, with no intervening receipt. These facts carry every measured input and the turn bits into the covered menu.

## One grant can distinguish what five leave equal

Use 21 and 38 with 21 occupied and 19 starting. Compare starting doors 01021201 and 01020101 in order 19, 8, 21, 38, 23, 10, 3, 40. At threshold 48 on either priority, the readings are identical.

| H at receipts 2, 5, 6 | W at 3, 4, 5 | A at 5, 6 |
|---|---|---|
| (15, 0), (33, 3), (39, 3) | (1, 2), (2, 2), (3, 4) | 3, 5 |

With five grants both give four starts. With **one** grant the [control](contrast.json.gz) gives four and eight respectively, still with eight returns. The control was predicted by the payment rule before the new acquisition. Equivalence for one intervention can lose a measurable distinction under another. This is a driven routing effect, with no assumption about quantum probabilities, proper time or gravitational redshift.


## Replay

From this folder run `python3 -IBS three.py` to compare the archived readings and check the bound. With the native model environment run `python3 -IB mixed.py` and `python3 -IB contrast.py` to reacquire both traversals and registrations. [Earlier archive checks](README.md#reproduce) verify the training data.
