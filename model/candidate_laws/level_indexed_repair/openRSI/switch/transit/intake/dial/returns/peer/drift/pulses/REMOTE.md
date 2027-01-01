# How early can 131 predict what 170 will read?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** At its lifetime receipt 101, observer 170 records the latest credit it has learned of observer 135. Can observer 131 tell what that mark will be from its own earlier records? On 90 purchases **two fixed reporting partners are necessary and sufficient by 131’s receipt 110**. Adding 23 purchases raises the minimum to three. One report from 50 at receipt 108 makes the difference.

[Records on 90 purchases](remote.json.gz) · [Additional grants](third.json.gz) · [Exact replay](remote.py) · [Earlier comparison at 131](SPLIT.md)

## What the two observers compare

Take opening B after 18’s receipt 57 with ordinary priorities. Move one unit from 46 to 14, add seven at each of the twelve buyers and two at 135. Add one unit at a buyer or one each at two buyers, allowing repeats. These give twelve singles and 78 doubles. Use the [same unprobed preparation](FURTHER.md). There is no later grant at 131. Announce the menu without revealing the purchase.

At a receipt of 131, use the signed book through that receipt and the indicated reports of other observers' lifetime credits. Choose partners before the purchase, from the even lane. Compare separate registrations on matched copies. Both traversals preserve the signed records and return the same reports. For the lower bounds, reconstruct all potential reports by tracing matched payments through the opening. An unreached partner gives zero.

The target is the mark of 135 at 170[101] regardless of who made the payment. **The forecast precedes the target.** At 131[110] observer 131 has made 29 issues to 170 since the settled cut. At 170[101] observer 170 has received 33 from 131, or 32 on the double at 50. At least one intervening payment therefore carries the order. The replay makes this strict comparison at each decision below. No rate or common time origin enters.

## What failed outside the twelve

On singles, at 131[105] predict 117 if the report of 50 is 205 and 118 otherwise. Alternatively predict 117 if the report of 14 is 325 or 326 and 118 otherwise. Both rules were chosen on the singles. Both fit all twelve. Through 104, buyers 12 and 31 agree on the signed book and all possible reports and give different targets.

On the 78 doubles the unchanged rules get **20 and 18** right respectively. Always answering 118 would get 62 right. There are two readings of 117 and fourteen of 120. This excludes using the singles rules on this larger menu.

## What the 90 records determine

Build a table keyed by the signed book at the deadline and the specified readings. Answer only if every matching purchase has the same target. A nonempty table entry gives an exact implication on this menu.

* Through 109 the single at 12 and the double at 12 agree even with all possible reports. At 110, 12 reports 336 versus 338. The targets are 117 versus 118.
* Through 110 the following pairs have identical signed books and different targets. Each row lists **every** even partner whose history could separate the two.

| First purchase | Second purchase | Possible partners |
|---|---|---|
| 12 | 12 and 14 | 12 |
| 5 | 5 and 14 | 14 or 46 |
| 14 and 46 | 46 | 14 or 50 |

Consequently the only possible pair is **12 and 14**. Reading each at credits 106, 108 and 110 works. The six readings with the book give 86 distinct inputs on 90 purchases. Using their entire histories gives 89. The repeated full input belongs to 14 and 31 versus two at 31. Both give 118.

**One fixed partner.** The replay lists eight pairs whose sets of possible partners through 118 have empty intersection. With 14 alone retain its marks at 109, 113 and 119. At each stop keep only purchases consistent with the observations. Answer as soon as the target is determined. This resolves 47, 33 and 10 purchases respectively. The double at 50 resolves at 109. For the double at 12 versus the single at 27, 14's marks at 119 are 350 and 349, predicting 118 and 117.

**If told there are two additions.** On doubles alone 46 at 107 and 112 suffices with the book through 112. This gives 48 inputs. Three comparisons in the replay exclude every single partner through 111 and all except 46 through 112.

## An additional grant tests the tables

Take the two purchases with the same full input through 110. Add one initial unit at the same buyer on each side, for each of twelve choices. These are twelve comparisons and 23 distinct new purchases because one funding vector repeats. The six readings and signed book stayed equal in only three comparisons. The target stayed equal in seven. Both held together in two.

Apply the two tables unchanged, counting distinct purchases. A matching pair in the last column is two different new purchases giving the same input. Count all unordered pairs within each group.

| Table | Correct | Wrong | No entry | Distinct new inputs | Matching pairs, of which conflicting |
|---|---:|---:|---:|---:|---:|
| 12 and 14 through 110 | 8 | 0 | 15 | 18 | 5, of which 1 |
| 46 through 112 | 9 | 4 | 10 | 9 | 32, of which 14 |

**The decisive addition is at 44.** On (14,31,44) versus (31,31,44), even the full histories from 12 and 14 agree through 110. Observer 170 sees **118 versus 120**. The common input was absent from the earlier table. At 131[108] only 50 distinguishes the two among all permitted partners, reporting **212 versus 213**. None separates them earlier.

No pair can therefore cover the enlarged menu by 110. Add that one mark of 50 to the six earlier readings and rebuild the table. There are 100 inputs on 113 purchases with no conflicting answers. This proves sufficiency on the enlarged menu after inspection. The only transfer scores are those for the unchanged tables above. This test concerns the reading at 170. Identifying a duration from these readings and relating it to gravity remain open.

Run `python3 -IBS remote.py` here. Use `python3 -IB remote.py --acquire` in the reference environment to repeat the native registrations.
