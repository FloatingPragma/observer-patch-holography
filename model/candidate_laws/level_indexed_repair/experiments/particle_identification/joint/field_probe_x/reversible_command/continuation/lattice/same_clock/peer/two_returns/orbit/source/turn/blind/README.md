# P can resolve a tie lasting 72 turns

**2a and 2b · Two bounded Level 202 placements.** In [two earlier releases](../../disturbed/README.md), P = 662994 counted the same number of deposits at every intake from 31 through 102. H = 662999 dated the returns from X differently. Here P repeats each preparation to intake 48, spends 25 units through its usual doors and resumes service. P needs only the sizes of the next thirteen intakes to predict H's answer given one early reading at H. The decoder receives no sender names.

[Initial predictions](PLAN.md) · [Matched clock control](OFFSET.md) · [Acquisition](acquire.py) · [Independent settlement](verify.py) · [Readout](read.py)

| Preparation | P's next thirteen sizes minus two | H's X reports after 25 issues | H's X reports after 26 issues |
|---|---|---|---|
| U30 | 111101010010**1** | 78, 86 | 79, 87 |
| W43 | 111101010010**0** | 73, 81 | 74, 82 |

The extra payment in the last column goes to H. P sees the **same thirteen sizes** as in the middle column. H's local count advances by one. Both forecasts use the earlier X report at 15 on H's P receipt count. Each measured return spans three P receipts at H.

## Why thirteen counts work

Use the [same openings and doors](../../../../PLAN.md). P, H and D start at 321 each. S, X, F and Y have one each. Every ordinary intake at P follows three issues. Through intake 104, P gets one H receipt each time. H counts receipts from P. After P's intake 22, add k at S and n−k at X, with n in {3,4} and k in {0,1,2,3}. Use the eight A schedules and the two continuing U and W [fast schedules](../../disturbed/protocol.py). Here all grant stops count **ordinary intakes at P**. Extra issues during the command give real receipts at the other ends. In particular F's P count runs nine ahead after 25 issues.

The command holds other service while P pays from its own balance. It sends nine to F, eight to S and eight to H. The [two local cycles](../wheel.py) and the saturated drive supply the calibration.

1. **F pays P on all thirteen turns.** Every ordinary turn brings F two deposits from P and D. Suppose F has made all three issues on each of the preceding i−1 turns. It then paid Y each turn. By F's next opportunity Y has made at least i−1 issues in total since the command, returning at least ⌊(i−1)/3⌋ to F regardless of the starting door. F can therefore pay all three again whenever $9+\lfloor(i-1)/3\rfloor\ge i$. This holds through 13. Extra nonnegative grants on that branch preserve the bound under the same regular service and drive.
2. **One subtraction recovers the slow response.** Remove two payments per intake, one from H and one from F. The eight possible slow advances $a=k+3(n-k)$ modulo eight give eight distinct strings. The reader generates these from the door order and the eight extra S payments. At the first placement twelve digits still leave two alternatives. At the second twelve suffice.
3. **Convert a phase to a comparison.** Let s and h be the actual extra receipts at S and H. At the ordinary close numbered t by P, H has counted t+h payments from P. The slow cycle has advanced by a+s relative to its opening calibration. After the transient, an X report seen earlier at q₀ in 9–16 predicts the dates q in 73–88 at H satisfying

$$q+a+s-h\equiv q_0\pmod 8.$$

The replay checks the return to the ordinary cycle by intake 61, every earlier and withheld mark comparison, and each local receipt count at matched closes. No duration is assigned to an issue or inferred from the dates.

## What can go wrong

* **Pay one fewer unit.** All 20 scheduled releases still work with 24 issues. The bound now guarantees only eleven turns. In a [follow-up](edge.json.gz) keep the two slow splits of U30 and W43 and replace their fast grants by (3,1) and (2,2) at (F,Y) after intake 23. At the first placement F misses payment thirteen on the first copy. Both answers now read 1111010100100 despite different X dates. At the second placement one answer falls outside the table. With 25 issues all eight follow-up dates are right. This tests the guarantee for this protocol. It gives no universal minimum price.
* **Ignore H's extra receipts.** Compare 25 against 26 at P 662994 and 26 against 27 at P 1728332. On the latter pair both send nine to S. On both pairs only H gets the last payment. Across 20 matched comparisons P's thirteen sizes stay fixed and both dates move one place later modulo eight. Omitting h misses all 40 dates on the nine-H copies. This extends the [short command check](../../disturbed/offset/README.md) to an anonymous readout during continuing disturbances.

The [first panel](books.json.gz) gives 40/40 dates with 25 issues. The [matched control](offset.json.gz) adds 60/60 dates in 30 new releases. With the four further 25-issue follow-ups this is **108/108 dates in 54 releases**. The measurement distinguishes a classical relative phase with supplied preparation, doors and control. It leaves proper duration, transmission delays, independent energy and quantum complementarity open.

## Do the shifted dates identify the same replies?

**Retrospective check.** For each of the 108 reports the [settlement replay](verify.py) follows the first arrival of that particular X receipt number at S, P and H. Each comes along X → S → P → H. The [reader](read.py) also checks every later S payment bit on intakes 62–80 against the cycle selected by the anonymous counts. These identities enter the audit only.

For example, in U30 at P 662994, X receipts 29 and 32 arrive via S in P's intakes 69 and 77. The same two marks reach H at 78 and 86 or at 79 and 87. Across all 20 matched comparisons all 40 original marks keep their X number and P intake. **Two move from 88 to 89.** Following them one place past the original window is essential. A new mark at 73 in the shifted window cannot stand in for the one that left.

## Replay

Run `python3 -IBS test_blind.py` here. The three archives contain 777,176, 154,968 and 577,164 delivered payments respectively, including the 24-issue controls. In the [native environment](../../../../README.md#replay) use `python3 -IBu acquire.py`, then repeat with `--edge` and `--offset`. Both frontier orders must give identical records. The decoder is tested before the withheld branch identities and H's later dates are compared.
