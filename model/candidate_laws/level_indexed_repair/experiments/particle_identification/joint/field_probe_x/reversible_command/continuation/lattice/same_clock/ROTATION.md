# Which neighbours will receive one extra payment?

**2a and 2b · Two bounded Level 202 preparations.** N can predict the differences between the receipts at W, P and Z using just one of its two instruments, read twice under different assignments. The [reserved test](ROTATION_PLAN.md) asked for the total modulo three. It passed **532/532 intervals in each assignment of the two mounts**. Reversing the change of roles without changing the rule failed exactly 196 times in each. The repeats check robustness to mounting and priority. They are repetitions of the same commands.

## What to compare

Use the [14-receipt laboratory](../README.md). Once N has registered its second lifetime receipt, have one laboratory run the original commands and the other change W to P, P to Z and Z to W in the selected donors d,e,e. Leave commissioning, the six N grants per block and the correction procedure alone. The controllers choose their actual corrections separately. Pair intervals by number from each commissioning. There is no common time origin.

From N’s uninterrupted local book in each lab, the decoder emits only the change in B. It uses the entries through receipt seven of the 14 new receipts. The predictor gets two such changes, with no A, commands, ledger lengths or buyer counts. Subtract the rotated change from the original one, modulo three. Only then compare the answer with what W (32670721), P (33363969) and Z (33358343) received from N (33358336) through the 28th buyer payment of that interval. Issuing can continue after receipt 14. The checker matches every payment in both books, including those late issues.

## Why the subtraction works

For each selected donor, the rotation adds one to its B increment if it is a leaf, zero if it is N. Both correction and inquiry grants contribute zero modulo three to B. Write L for the number of leaves among d,e,e. The difference we report is therefore −L modulo three.

N begins and ends with one unit. It takes in 14 payments, receives 18 inquiry grants, 3−L selected grants at N and c correction grants at N, where c is 1, 4 or 7. It issues 35−L+c payments, congruent to −L modulo three. All go to the three neighbours. The first residue A changes by L modulo three, giving a second check. No assumption about the distribution or independence of d and e enters this proof.

**Further consequence checked on the same records.** N pays W at commissioning and then cycles P,Z,W. Whole turns contribute equally. Thus even with the complete turns hidden, the predicted remainder and the last starting door determine exactly who receives an extra payment. Advance the door by that remainder for the next comparison. All 532 triples after subtracting their minimum agree on each mount.

## Two ways to fool a weaker instrument

In the opening comparison B stays fixed in the original lab. Each two-command history gives each neighbour 27 payments in total. The first interval differs.

| Commands | First receipts at W,P,Z | Next receipts | Predicted remainders |
|---|---|---|---|
| ZN then NZ | 13,14,14 | 14,13,13 | 2 then 1 |
| NZ then ZN | 13,14,13 | 14,13,14 | 1 then 2 |

Even **both** endpoint instruments can miss a full turn. Intervals 6 and 13 give the same (A,B) at both ends on both the original and rotated settings, (1,1) to (1,0). In the original lab W,P,Z each counted **12** in interval 6 and **11** in interval 13. The intervening books distinguish them. The two endpoint reports cannot price a full turn or bound the wait between grants.

The equal-weight assumption of the [two decay rates](../MODES.md) has dropped out of this comparison. The paired drive, orientation, funded clearances and endpoint correction remain supplied. Both measurements admit the classical explanation above. This does not establish a quantum phase, an autonomous frequency or a physical second.

In a [separate clock test](BATCH.md), changing when one grant arrives keeps the neighbours’ entire books fixed. It changes which assignments of elapsed time can account for their payments.

## Replay

Run `python3 -IBS rotation.py` here to read the [six recorded books and their matched ledgers](rotation.json.gz). The [reader](rotation.py) verifies the predictions before scoring them against reconstructed signed payments, with each complete ledger checked against its deposited digest. With the native dependencies run `python3 -IB run_rotation.py` to repeat the [acquisition](run_rotation.py) and check all six runs byte for byte.
