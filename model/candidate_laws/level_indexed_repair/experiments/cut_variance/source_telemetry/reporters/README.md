# Can two reporters give a second chance to hear one fact?

**Observer 0 can learn about a second move from the late arrival of a report about the first.** The two authors each report the same fact correctly. By the time 0 has written 130 entries, the absence of one reply can distinguish two placements. The order of the other payments can also tell them apart. The number of authors alone gives neither the chances of hearing a fact nor the entropy change of the record.

## 2a · What 0 asks

Use [the paid query](../README.md) on the bounded Level 202 patch with its absorbing edge. Four grants enter before the question. Two can move, one from 4 to 13 (X) and one from 6 to 1 (Y). Observer 0 admits 32 units and marks the question. Each reporter counts its own issues less receipts less three immediately before its first question receipt. This gives its source grant by [local balance](../SourceBalance.lean). Thus 4 and 13 read the same move from opposite ends. Observer 6 reads the other move.

The [plan](PLAN.md) sets five ways to answer. The two answer fields each have positive symbols for both values. The mark for the question takes the remaining bit. This apparatus and the preparation weights are supplied. The ordinary local payments carry the marks. A stop counts issues and receipts in 0's query, starting at one. A credit counts receipts only.

## 2b · Do the answers arrive independently?

The doors of the earlier queries on 1499 to 1501 agree at all four recorded stations. Use openings 1502 through 1510 for the test, with all four placements equally frequent on each. On the 18 cases where X stayed at 4, by query entry 96:

| Missing reply | Cases |
|---|---:|
| From 4 | 13 of 18 |
| From 13 | 16 of 18 |
| From both | 13 of 18 |

Multiplying the two miss fractions gives 52/81. The actual joint fraction is 13/18. Every time 13's answer arrived by this stop, 4's did too. When X moved, 4 missed 8 of 18 and 13 missed all 18. Multiplication then agrees trivially. Copying the first reply into the second field gives identical arrival dates on every trial. These are exact frequencies on this finite menu. They exclude independent delivery given X for this menu. Other deadlines can favour the second reporter. On 1508 with only Y moved, 13 reached 0 at entry 89 and 4 at 90.

### One fact can give two answers

At entry 130 on 1503 the reply from 13 is missing only when Y alone moved. It arrives at 131, on the 50th receipt of the query. On 1504 the reply is missing only when both moved. It arrives at 133, on receipt 51. Both replies identify X when present.

Here is the fewest wrong guesses of **the pair (X,Y)** in the 36 cases at entry 130, without giving the decoder the opening number. Group identical readings and choose a most frequent pair in each group. This uses the measured table itself, with no prediction about further openings.

| Reporters | Two answer fields, including absence | Fields and first arrival dates | All query bytes through 130 |
|---|---:|---:|---:|
| None | 27 | 27 | 10 |
| 4 alone | 18 | 2 | 0 |
| 4 twice | 18 | 2 | 0 |
| 4 and 13, both X | 16 | 0 | 0 |
| 4 and 6, X and Y | 0 | 0 | 0 |

The middle column is a follow-up using each first reply's query entry and credit. With both different moves reported, every pair arrives by entry 125. The planned 160-entry stop does not exist on 14 of the 36 cases. To keep each opening's four placements together, the 160 comparison omits all of 1504, 1506, 1508 and 1510. On the five complete test openings the copied symbols carry one bit and the X and Y symbols carry two at equal exposure. All openings enter the earlier stops.

### Which entropy would enter the area balance?

Within an opening give 00 and 11 probability t/2 each, and 10 and 01 probability (1−t)/2 each. Both moves stay individually fair. Write h for binary entropy in nats. The source pair has entropy ln 2 + h(t). At entry 130 on 1503 and 1504, the single reply and its copy carry ln 2. With 4 and 13 one value of X has two distinguishable Y outcomes and the other has one. Hence the two fields carry ln 2 + h(t)/2. The whole query prefix with even one reporter distinguishes all four.

At t = 1/4 the entropy slopes per unit t are therefore 0, ln(3)/2 and ln(3) for a copy, two authors of X and the whole prefix respectively. At 1/2 all three vanish. At 3/4 their signs reverse. The unresolved entropy slope equals the source slope less the read slope, since a fixed opening and placement determine the reading.

On the **same** two-author trial at 1/4 the field and whole-prefix slopes differ by ln(3)/2. If both are proposed as the only varying entropy with the same area term at fixed proper volume, at least one balance misses by ln(3)/4 or more. Subtract the two residuals and use the triangle inequality. The [finite gravity implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) needs a physical choice of record, the ordinary source and an independent area calibration on that volume. These slopes measure sensitivity to the supplied weights.

### Motion and timing control

On all 240 trials the native replay matches each working payment with its receipt and checks its payload. For a given opening and placement every local sequence of paid doors and every local receipt count agrees across the five instruments, including eight further single grants released at 0 one at a time after clearance. This equality follows also by induction in [the service rule](../../../../service.c). Changing a mark changes no stock, paying door or incoming priority. This detector is insensitive to the marks. Work in grants and transfers leaves the apparatus cost and proper geometry open.

## Replay

Run `python3 -ISB decode.py` for the [readings](readings.json). The [compact archive](books.json.gz) keeps the four local prefixes and query books, 0's later directions and stops, ticket totals and a digest of all directions and stops. Each first-answer triple gives the bit, query entry and query credit. Missing answers have three nulls. Add the listed starting counts for absolute dates. The two slopes in each row refer to the reading and the unresolved pair.

With NumPy and the law's compiler environment, `python3 -IB collect.py` repeats the [native acquisition](collect.py), checks the other stations and compares the decompressed archive byte for byte. [Decoder](decode.py)
