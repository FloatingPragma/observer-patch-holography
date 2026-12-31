# Can we cancel a delay in the detector?

**Observers 135 and 215 both saw the return on 80 releases. Diverting the payment removed both returns in all 16 controls.** Two disjoint calibration samples give the two intervals equal duration if delays repeat for the same payer, home and next recipient. A detector remembering just its last entry can spoil that equality. Four preliminary trips let us cancel registration delays that depend on the last 24 payment entries.

This is level-indexed repair v0.1 on the [settled bounded Level 202 account](source_race.py) q97, seed 1477. We supply the mounting, the extra unit at 266 and the controller. These are exact checks over the specified preparations in both service orders. The two samples share the same patch. Their agreement gives no statistical error estimate. The final law remains open.

## 1 · What do we follow?

Launch one unit at 170 and let the repair settle. On copies, park one unit at a named receipt. The remaining payments stop. The price for paying the three neighbours rises from two grants to three. Replacing the unit restores the price and the entire remaining journal. This holds at 736 marks on the [first releases](peer_close.json.gz) and 384 on the [shorter routes](peer_trim.json.gz). Only the copies undergo this test. The paid unit can do work. The test leaves open its inertia, charge, spin and identity.

## 2a · What changed in the records?

For each of 16 [earlier routes](PEER_SERIES.md), keep the direct release as a reference. Change the reply from 131 after it hears 170. The [predictions](PEER_CLOSE_PLAN.md) cover four ways of returning the payment and one diversion. On all six settings every release journal agrees through the second receipt at 135. The original interval at 135 ended there, on hearing 100. Here we wait for 170 again.

| Observer | Payers on the 80 complete routes | Payers on the 16 diversions |
| --- | --- | --- |
| 135 | 170, 100, 174, 170 | 170, 100, 174 |
| 215 | 264, 260, 170, 264 | 264, 260 |

The diverted payment ends at 207. Among the complete routes, count the issues at 131 between hearing 170 and repaying 170. If 131 paid 168, add one when 168 paid 213 before returning the payment to 131. This gives e = 0, 1, 2, 2, 3 on direct, one, two, split and three. The two ways of getting 2 differ at 131. On two it pays 168 first. On split it pays 96 first.

Observers 172 and 166 can compare two more returns, from 217 and 211 respectively. We noticed this after the first experiment. We then [predicted a change confined to the last of the four intervals](PEER_TRIM_PLAN.md). On two and split, aim the first payment at 98 towards 133. All 32 releases still agree with their original routes through the second payment from 217 to 172. Between that mark and the second payment from 211 to 166, the trip from 98 to 129 and back disappears. The later route can change.

## 2b · What duration follows?

Use the [earlier reading](PEER_SERIES.md) d from zero to six. It uses only reports through the second receipt at 135. For each observer take the interval from the first to the second receipt from the stated payer. Set Q = 66 + d + e. The unit g is the increment of the short clock at 52.

| Route | At 135 | At 215 | At 172 | At 166 |
| --- | --- | --- | --- | --- |
| Direct | Q | Q | Q + 9 | Q + 10 |
| One or split | Q | Q | Q + 2 | Q + 5 |
| Two or three | Q | Q | Q | Q + 4 |
| Shorter split | Q | Q | Q + 2 | Q + 4 |
| Shorter two | Q | Q | Q | Q + 3 |

For example, at d = 0 the two shorter routes both give 68 at 135 and 215. At 172 and 166 the shorter split gives 70 and 72. The shorter two gives 68 and 71. These numbers are conditional timing predictions. The payments themselves carry no elapsed times.

### How to check the ratios

Suppose a receipt from p at h leads to an issue to v. Assume the delay to its receipt at v, including handling, repeats for that triple. This is stronger than allowing delays to depend on [both local histories](PEER_WEIGHT.md). Match issues to receipts by direction and occurrence. For any two paths between the same events the signed difference of their delays vanishes.

Use the first 14 and last 15 [pulse releases](peer_clock.py) separately. We chose the split and baseline 66 on earlier direct routes. Omit the first intake at each station in the calibration, since an empty station can keep a payment. Use only the pulse books to form the equations. The ranks are 1,014 and 1,007. In each sample use a return spanning two passages.

| Sample | Starting receipt | Next receipt | Ending receipt |
| --- | --- | --- | --- |
| First | Third from 5 at 0 | Second from 0 at 5 | Fourth from 5 at 0 |
| Second | Tenth from 79 at 110 | Eighth from 110 at 79 | Eleventh from 79 at 110 |

In each case the difference between this return and the increment at 52 reduces to zero by integer elimination. So does each interval in the table less the indicated multiple of this return. The [reader](peer_close_read.py) checks all 448 comparisons against each sample. No equation from the 112 complete flights enters either calibration. Extending the same delay rule to the opening receipts of a flight is an assumption.

Even if each release has its own positive rate factor multiplying all delays, the circuit equations still follow after dividing by that factor. Within one flight the ratios survive. A common time unit across releases then requires another comparison.

### How one bit defeats the comparison

At 135 the last paid entry before release is a receipt from 174. The next is a receipt from 170. That pair never occurs at 135 in the 29 pulse books. Delay a receipt from 170 at 135 by one small unit just when the preceding entry was a receipt from 174. Only the opening mark changes on each complete flight. The interval at 135 shortens and that at 215 stays fixed. All calibration dates stay fixed.

For a strict example, label matched payments by integers k consistent with the books, increasing by one along each timed passage. The [order check](peer_response.py) uses only local entries. Put each issue strictly between 16k − 4 and 16k − 3 in local order. Put receipts at 16k + 2, 16k + 4 or 16k + 6 in incoming slot order. All passage delays then depend only on the triple and g equals 32. The reader checks every strict order again with the one-unit change above. These assignments show compatibility. The integers have no physical clock interpretation.

### How to cancel a detector delay

On the [four corner settings](PEER_PERIOD_PLAN.md) for each of direct, two, split and three, start four preliminary trips on the same account. Each time, park the returning unit at 170 when it hears 215. Complete each unfinished cycle of three exits with paid turns and park the proceeds. Across 64 preliminary trips this takes 3,088 additional turns, apart from the launch grants. No reset payment reaches or leaves 135 or 215. The controller acts outside the final flight.

On every [fifth release](peer_period.json.gz) the entire free journal equals the original. Each preliminary trip adds the same six local entries as the interval under study at each of 135 and 215. At both ends of each final interval the preceding 24 entries coincide. The preceding 25 differ. The comparison uses the uninterrupted local payment books, including the paid setup.

Allow an additive registration shift at each receipt. In a passage the correction is the shift at the end less the shift at the start. In every calibration circuit these terms cancel. Along a flight only the endpoint shifts survive. When the shift is a fixed function of the contact and the preceding 24 local entries, those two shifts agree at each of the two warmed detectors. Their ratio of durations is again one under the stated rule for passage delays. The other two detectors have no such guarantee.

### Can the delays themselves depend on the last 24 entries?

**Yes for agreement across five observers.** This further result came from inspecting the preliminary trips. It needs neither pulse sample. In each final flight the same payment sequence occurs twice.

~~~text
170 → 135 → 174 → 219 → 264 → 215
~~~

Each of the five receivers hears its indicated payer at entries one and seven of the final flight. At each home the preceding 24 entries match, including through the three intermediate homes. No reset transaction reaches them. The next issue also matches at each home. We checked both traversals in all 16 cases.

Suppose receipt dates admit one additive comparison. On each of the four links between receivers, allow the delay from receipt to receipt to be any fixed function of the link, the two current contacts and the previous 24 payment entries at both ends. The functions can differ by link and by flight. Put no delay rule on the rest of the trip.

For neighbours x and y, write t(x, i) for the date of the indicated receipt on traversal i. The arguments of that link's delay function agree, so

\[
 t(y,2)-t(x,2) = t(y,1)-t(x,1)
 \quad\Longrightarrow\quad
 t(y,2)-t(y,1) = t(x,2)-t(x,1).
\]

Applying this comparison four times gives equal return intervals at all five homes. It fixes no value in g. The numeric table still needs the stronger assumption above.

A delay that uses the 25th entry can break the comparison. For example, shift the opening receipt at 135 by a small amount when the last 25 entries match its opening history. That history differs at the closing receipt. The previous flight orders survive for sufficiently small shifts. The delay changes on the first link by the difference in the two endpoint shifts. A changing rate or a counter that remembers earlier visits also remains possible. An independent clock must distinguish these alternatives before we can infer proper time. No conversion to rest mass follows.

## Replay

Run the reader with the standard library. The other commands use the native dependencies and check both service orders against the archives.

~~~sh
python -IBS peer_close_read.py
python -IB peer_close.py
python -IB peer_close.py --trim
python -IB peer_period.py
~~~
