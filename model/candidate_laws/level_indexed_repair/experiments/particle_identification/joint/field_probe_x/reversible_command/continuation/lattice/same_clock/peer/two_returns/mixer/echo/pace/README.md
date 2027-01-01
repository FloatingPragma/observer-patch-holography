# Can a recipient tell how long a relay waited?

[A comparison without fixed delivery times](RATES.md) brackets 99 Y receipt intervals between 126 and 130 sender intervals.

[How much must F remember?](MEMORY.md) The last three operations and the current operation suffice for a strictly increasing clock with a regular incoming stream. Two prior operations can fail. The [same calibration on a different branch](#changing-the-source-and-the-recipient) predicts the marks at X.

**2a and 2b · Level-indexed repair v0.1.** On four reserved releases Y predicted how many payments F would receive between a particular deposit and its next reply. **All 248 counts agreed.** Moving a grant changed the wait by two receipts at F. Y could read that change even though its own sequence of payment doors stayed identical. The observations measure a delay in F's local credits. The same records still allow a continuous range of travel times. The final law remains open.

[Forecasts in order](PLAN.md) · [Calibration and control runs](books.json.gz) · [Two moves](double.json.gz) · [Later moves](late.json.gz) · [Reader](read.py)

## How Y dates a payment

Use the [same two bounded Level 202 placements](../../README.md#the-apparatus). P and D pay F. F also receives replies from Y. Y and H register each other. Each payment reaching Y carries the latest H receipt number known there. The experimenter gives P 112 units after contact 28, twice the [earlier grant](../README.md). The opening, preparations, registration, grants and copies are supplied.

| Y | H | F | P | D |
|---:|---:|---:|---:|---:|
| 662980 | 662999 | 663005 | 662994 | 663006 |
| 1727670 | 1728345 | 1727667 | 1728332 | 1727676 |

1. On a separate FS preparation at each placement, H counts receipts up to the start of its qth triple of issues. Pair this credit with the number q + 1 for q from 28 through 155. Freeze the table before using it on the other preparations.
2. On a test copy Y looks up each arriving H mark from 55 through 332. Its answer k predicts that F had received exactly k payments from P and k from D before sending this payment. No opening label, remote book from the test copy or schedule enters this reading.
3. At F count both deposits independently up to that issue. Match the issues to the receivers by door and ordinal through settlement. The reader also checks that the local window selects exactly the payments after 29 through 156 P deposits. An unknown mark would fail the test.

Why add one? During full funding P receives H's report of its previous close and passes the report to F. If F pays Y in this group, Y learns the mark of that close. The prediction requires H's sequence of close credits to transfer across preparations and requires no later report to overtake it. The [replay](read.py) checks both the credit table and the deposit counts. Even combining the two tables gives **186 distinct marks with no conflicting dates**. This last comparison uses both calibrations.

| Test in the extension beyond 92 deposits | Copies | Correct pairs of counts |
|---|---:|---:|
| Ordinary preparations, excluding the two FS calibrations | 14 | 672 / 672 |
| Opposite moves around groups 66 and 82 | 4 | 192 / 192 |
| Opposite moves around groups 98 and 114 | 4 | 204 / 204 |

The 1,068 comparisons share calibration data and overlap within histories. They are exact counts on this preparation. No sampling or extrapolation to a whole sphere is assumed.

## A wait on F's clock

On the last four copies give F doses 1, 7 and 1 after its P contacts 97, 101 and 114, or 98, 101 and 113. Keep VS at the first placement and FS at the second. For each k from 93 to 154, Y takes its first decoded value at least k. Call the excess over k the number of skipped groups. Y predicts twice that excess plus one credit on the first placement, or twice the excess on the second.

At F start immediately after the kth receipt from P. Stop at F's next issue to Y. Count intervening receipts. At the first placement D pays after P in the same intake. At the second it pays before P. This accounts for the one-credit difference. If F skips Y there is one more intake with P and D and no intervening leaf reply. The receiver would be wrong if another payment intervened. The reader checks the actual word at F.

| F receipts before the reply | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Predicted and observed | 100 | 100 | 24 | 24 |

After P deposit 99 the first schedule gives the longer wait. After 115 the second does. Counting from either P or D, the difference at F is **two credits and four operations** including the final issue. On each placement all payment words outside F agree when the marks are removed. H's complete registration agrees. Only two delivered marks change at Y.

| Y | Receipt 75, first / second schedule | Receipt 90, first / second schedule |
|---|---:|---:|
| 662980 | 204 / 207 | 242 / 239 |
| 1727670 | 204 / 206 | 241 / 239 |

## Comparing the waits without synchronizing clocks

There is a short test within F's book. On the first placement the last stretch of both waits, from the final P deposit to the issue to Y, reads 450. On the second it reads 51. If the two matching stretches take equal times within a run, the difference of the waits is exactly the P arrival interval from 99 to 100 on the first schedule and minus the interval from 115 to 116 on the second. This needs no clock at Y. The equal durations remain an assumption. In particular the 63 intervals from P receipt 93 to 156 at F span four, five and six local operations 24, 36 and three times respectively on each schedule.

At F start a wait with P deposit k and stop at the next issue to Y. On the first schedule the wait after 99 crosses deposit 100. The wait after 115 ends before 116. On the second schedule these comparisons reverse. This order test uses only F's book. With strictly positive local gaps, each long wait exceeds the local interval to the next P receipt and each short wait is smaller than its corresponding interval.

A stronger inference needs a rate premise. Suppose the P launches are steady, and that equal increments of Y's decoded scale correspond to equal durations. Allow the two rates and origins to differ. Suppose each of the two links has stable travel time in this run. Use the P period as unit. Then the dates **at F** are

* $k+A$ for the arrival of P deposit k,
* $rs+B$ for the issue that Y dates s.

Here r is unknown. A and B include the origins and flights. The reader checks on both late schedules that Y's receipts 23 and 121 date issues after 29 and 156 deposits. At each endpoint s, the issue follows arrival s and precedes arrival s+1. Subtract the two inequalities to obtain $127 |r-1| < 1$. This constrains a rate ratio without assuming that the periods agree.

Let W be the duration from the P arrival to the next issue to Y. The following comparisons are within each run. They cancel both unknown offsets.

| Schedule | Slots of the next issues after deposits 99 and 115 | $W_{99}-W_{115}$ |
|---|---|---|
| First | 100, 115 | $16-15r$, within $15/127$ of +1 |
| Second | 99, 116 | $16-17r$, within $17/127$ of −1 |

For a timing error allowance e, let the sum of the worst absolute arrival and issue errors be at most e in these units. Include flight variations in those errors. The two endpoint constraints give $127 |r-1| < 1+2e$. The two tolerances in the table become $15(1+2e)/127 + 2e$ and $17(1+2e)/127 + 2e$. Both signs survive for $e<55/144$. The books supply the endpoint order and the slots. They provide no independent bound on e or guarantee of steady rates.

## Why a constant conversion failed

The original 28 releases give 1,356 comparisons. For a delivered mark m the integer part of 52(m + 10)/113 fits every one. It maximizes the minimum distance to an edge of the unit slot [k, k+1] over affine functions of m. The closest edges have distance 5/113. To see optimality use the (m, k) pairs (79, 40), (127, 63), (192, 92). The middle mark is the average of the others with weights 65/113 and 48/113. Averaging the two upper limits and comparing with the middle lower limit leaves only 10/113 to divide between the two margins.

Frozen on the 16 extended ordinary copies including FS, the rule missed **254 of 768** payments. It missed 64 in each set of four double moves. The following test allows a different conversion even on a single copy.

Assume P launches to F one period apart. Take each of the flights from P to F and F to Y to have its own fixed duration. At F the issue to Y lies strictly between the kth and (k+1)th P arrivals. Hence a date at Y affine in its own receipt ordinal j and the delivered H credit m must satisfy

$$
 k < a j + b m + c < k+1.
$$

The origin and both flights are absorbed in c. On **each** double move around 66 and 82 at Y 1727670 the following four readings suffice.

| j | m | k | Weight |
|---:|---:|---:|---:|
| 23 | 55 | 29 | 621 |
| 48 | 127 | 63 | −724 |
| 69 | 177 | 86 | −159 |
| 120 | 328 | 154 | 262 |

The weighted sums of j, m and the constant column all vanish. Use the upper limit for positive weights and the lower limit for negative ones. Their weighted sum is −46. Even widening each end by e periods requires 0 < −46 + 1766e. Thus **e must exceed 23/883**. The formula (29j + 394m + 4176)/883 reaches the limiting weak bounds on all 99 payments, so the infimum is sharp for this test. At Y 662980 the formula (60j + 472m + 4925)/1078 clears both edges by at least 75/1078. The exclusion concerns one placement and the stated timing assumptions.

## How much of the period can be travel?

Here is a separate, conditional timing question. Assign a unit period to P's and D's launches to F from 29 through 157, to H closes 28 through 155 and to increments of the decoded number at Y. The observers may use separate origins. Require **every** matched payment to take the same positive duration d and all local operations to be strictly ordered. Under these assumptions the exact range is

$$
 0 < d < 1/2.
$$

On every release P sends to F, F receives and sends back, and P takes that reply before its next launch for at least one pair of consecutive launches. This puts two flights and positive local gaps inside one period.

For the converse, date the kth launches at P and D, the kth close at H and a Y payment decoded as k by k times the period plus the offset below. The sign for D is positive on the first placement and negative on the second.

| Period | Flight | P | D | H | Y | Local order |
|---:|---:|---:|---:|---:|---:|---|
| 2 | 0 | 0 | 0 | 0 | 1 | ties allowed |
| 100 | 25 | 0 | ±3 | 26 | 75 | strict |
| 2 | 1 | 0 | 0 | 1 | 2 | ties allowed |

The [date checker](../../../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/equal_flights.py) replaces each receipt by the corresponding issue plus the flight, propagates the order constraints and checks the dates on all **384,531 matched payments** through settlement. Divide by the period in each row. Between the middle row and either endpoint take a weighted average of all dates with positive weight on the middle row. Every required equality survives and every local gap stays positive. The endpoint rows alone are inadmissible.

For a P launch, a reply via F and the next P launch, let W be the wait at F plus the time P spends after receiving the reply until launching again. Then $2d + W = 1$ in periods. An independent measurement of **the sum of those two waits** would determine d in this model. Counting credits at F alone leaves both the duration of a credit and the wait at P open. The records here do not establish proper time or distance.

## Changing the source and the recipient

The [source experiments](../../../orbit/source/README.md) start P with 321 units and change the funding of the branches. Keep the two FS tables from this experiment. [Before scoring](PLAN.md#transfer-to-bernhards-payment-source) we expected H's mark to depend on the count of P deposits in the paying relay's book, including on the slow branch. On that branch S takes the place of F and X takes the place of Y. No X observations enter the calibration.

The relay counts arrivals from P. When paying the leaf after k such arrivals, for 29 through 156, it predicts the mark of H's preceding close. The [reader](transfer.py) compares both the receipt ordinal and the mark in the leaf's book. It also checks for extra marks dating into this window and for changes to H's calibration.

| Branch | Source releases | Correct marks | Misses of the earlier straight line |
|---|---:|---:|---:|
| F to Y | 256 | 25,248 | 4,060 |
| S to X | 32 | 1,536 | 256 |

These are comparisons on existing releases. They share the code, the calibration and many early payments. In the first placement X 662830 receives mark 63 at receipt 13 in `00slow0` and 61 in `00slow1`. The table reads 33 and 32. On the fast branch, `00four` and `00free` have identical unmarked Y words on each placement. Receipt 24 carries 55 or 61, corresponding to 29 or 32 P deposits.

During full funding P pays each branch once in a triple. It has already received H's previous close. The leaf can return earlier information to its relay. The check would fail if such a return displaced the predicted mark, if a relay fell behind P or if H's sequence changed. The rule concerns these preparations and this interval.

The three timing assignments above, including the [local clock at F](MEMORY.md), also fit all **5,615,711** matched deliveries across these 288 releases. On the slow branch X takes the leaf's timing assignment. This tests the same arrival comparison across two different paths. The actual elapsed time between arrivals remains undetermined.

## What if P pays extra turns?

The [extra-turn comparison](CADENCE.md) predicts all 7,376 marks across X and Y from the ordinary calibration after correcting for surplus payments. The two leaves can receive the same mark at different times. Four local gaps fix the order under a stated flight comparison. Even two independently chosen steady rates cannot account for the arrivals at F on the active releases.

## Replay

Run `python3 -IBS read.py` and `python3 -IBS gap.py` here. They check the digests, independently replay the extended releases, match the books and check the timing assignments. With the reference dependencies, `python3 -IBu acquire.py` reruns the [native acquisition](acquire.py) in both enumeration orders and compares the decompressed bytes with all four archives.

Run `python3 -IBS transfer.py` for the other source and all its delivery checks. It uses the two [source archive digests](../../../orbit/source/read.py). The focused test checks all the mark predictions and controls. The complete timing replay on those separate archives runs in the standalone command.
