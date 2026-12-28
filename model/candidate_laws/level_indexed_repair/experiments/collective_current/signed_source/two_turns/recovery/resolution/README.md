# One observer counts zero to three captures on one copy

**Observer 33364068 counted 0, 1, 2 or 3 captured units correctly in all 456 held trials.** It marks its own outgoing payments. A receipt carrying that mark has brought news back from the meter. The observer counts each receipt without its own mark until a separately funded neighbour sends the closing ticket. All three catchers receive the same one-unit test grant in every trial. The meter can do the counting from its own notebook without knowing the occupied locations or fitting a table. [Native acquisitions and silent controls](echo.json.gz) · [Independent counts and examples](echoes.json)

| Captured units | Held exposures | Count from the meter’s own receipts |
| ---: | ---: | ---: |
| 0 | 24 | 0 |
| 1 | 144 | 1 |
| 2 | 216 | 2 |
| 3 | 72 | 3 |

### What the returning mark tells the meter

The original [task price](../README.md) saturates at two deposits. Compare a direct deposit at the left and right catchers with a deposit at all three. Both give the same seven actions at the meter, the same peers and the same local clock values. In both, the first meter task costs zero top-ups and the meter counts four ordinary receipts before closure.

There is one distinguishing measurement at **entry 4, credit 3**. The meter receives door 1, ordinal 1 from 33364071 in both preparations. Its payload in the pair contains the meter’s return mark. In the triple the same intake is unmarked. The first, second and third unmarked receipts in the triple come from 33363979, 33364093 and 33364071. The fourth receipt is marked in both preparations. Neighbour 33363979 closes both books at entry 8, credit 5. On the blank its closing ticket comes at entry 1, credit 1. [Paired records](echoes.json)

**Measured premise and implication.** Check both ends of every unmarked payment. On each tested history, they comprise exactly one copy of the registered lead from each occupied catcher to the meter, and no other payment. Each lead ends in one unmarked intake there. Their number therefore equals the number of deposited units. This tests **2a**, the meter’s reading, and **2b**, the paired tickets that identify its source. The independent inventory uses the admissions and payment books of the scientific flights. The local reader never receives that inventory. Projecting out the return mark reproduces every silent control word, including the old simultaneous collection on all 384 earlier exposures.

The apparatus supplies the markers, the three prepared leads and the simultaneous challenge. The count is a lower bound for a broader class of schedules on this apparatus. Equality needs a measurement of which unmarked paths actually reach the meter. The delayed release below gives a strict inequality. [Counting bound](BOUND.md) · [Lead layout](../recover.py) · [Independent reader](check.py)

The 72 triples extend the two-input flights. In 36, a third ordinary payment into the remaining vacant left or right catcher is witnessed at both ends. In 36, a known unit is deposited at the vacant diversion after the two other captures. Sixteen direct standards cover all eight subsets under both receiver priorities. The trials use the prepared complete Level 202 contact chart and reproduce at both collars. These are finite counts of actual native transfers. The physical rest energy of the incoming excitation remains open for OW-02.

### Controls that can give the wrong count

* **Change when the catchers release.** Keep the same return mark and occupied triple. Challenge left, right and diversion one at a time, with free clearance between them. At both priorities the meter counts two. Its processing of the first two captures has changed the guide encountered by the third. [Delayed control](late.json)
* **Read contact order alone.** On one copy, challenging left, diversion and right in that order gave eight different local words on eight direct standards. The frozen table transferred to the opposite priority on the same direct standards. On 456 actual flight preparations it gave 108 unseen words and mistook all 72 triples for left plus diversion. The same contact names can carry different information after a scientific flight. [Frozen calibration](decoder.json) · [Held comparisons and individual failures](readings.json)
* **Continue funding the saturated meter.** On the direct-standard pair and triple, four more grants at the meter after simultaneous collection leave the entire untagged contact sequence identical. The distinguishing mark in the simultaneous experiment is read on a genuine received payment. [Controls](calibration.json.gz)

From this directory run the following to reacquire both collars and check the stored records. The reader uses the Python standard library.

```sh
for group in calibration held echo late; do
    python3 -IB acquire.py "$group"
    python3 -IBS check.py "$group"
done
```
