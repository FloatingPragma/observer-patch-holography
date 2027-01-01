# Which clock reports reach 233?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1477.** On [moved A and B](../../CLOCK.md#what-was-measured), 233 records the same eleven signed payments. **A passive report from 2 distinguishes the trials on 233's first receipt.** If 233 keeps only the latest report, that difference disappears by receipt 3.

The [five-stop test](../LAUNCH.md) asks where receipt 4 falls between receipts 3 and 5. Its two minimum clocks predict fractions $5/7$ and $8/13$. **No single remote reader's delivered count reproduces either within 0.04** on these books. This checks a proposed way of measuring that fraction. The physical time of the middle receipt remains open.

## One report per receipt

Use the [passive comparison rule](../../../../../../SPEC.md#observer-notebooks-and-agreement) from the opening, with the cut at 18's credit 57. Keep each reader's own receipt count. At each receipt of 233, take the latest credit of the source that has reached 233 by any payment path. Both priorities at 27 and both service traversals give the table.

| Source | Receipts 1,2 on A | Receipts 1,2 on B | Receipts 3,4,5 on A | Receipts 3,4,5 on B | Receipt 6 |
|---|---|---|---|---|---|
| 2 | 20,20 | 19,22 | 28,28,29 | 28,28,29 | 34 |
| 20 | 18,20 | 18,23 | 29,30,32 | 29,30,32 | 32 |
| 52 | 42,46 | 42,47 | 63,64,67 | 64,64,67 | 72 |
| 110 | 15,16 | 15,16 | 24,25,27 | 24,25,27 | 31 |
| 186 | 3,6 | 3,6 | 9,10,12 | 9,10,12 | 15 |
| 280 | 0,0 | 0,0 | 0,3,3 | 0,3,3 | 3 |
| 37 | 16,16 | 16,18 | 24,26,27 | 24,26,27 | 28 |

The first six rows use separate native registrations with 233. One bit kept from the first row suffices to distinguish A and B. Compare this with the row from 110, which agrees throughout.

**The report of 37** combines two registrations. The native reader pair requires opposite lanes. The only payers of 233 are 186 and 280. Each registered 37 separately. Read 37's latest credit at each payer's last receipt before paying 233. Match payments by ordinal on each directed contact and take the running maximum. At receipt 4 the report of 26 comes from 280. Suppress just that report and the triple becomes 24,24,27. The two trials agree on the signed words under each registration. Combining registrations requires those matched replays.

## What the counts can decide

For each source with marks $a<b<c$ at receipts 3,4,5, try $(b-a)/(c-a)$. Both increments must be positive for a strictly advancing clock. Of 240 other readers in the books, ten on A and nine on B pass this test.

* Only 37 gives $2/3$.
* Readers 9,20,35,39,108,110 and 186 give $1/3$.
* Reader 79 gives $1/4$, joined by 52 on A.

The nearest errors are $1/21$ and $2/39$ respectively. Both exceed $1/25$. A delivered mark can lag its source or advance by several credits at once. This exclusion concerns uncorrected counts. It assumes no simultaneous readings at 233 and the source.

**A control that fits the middle reading.** To 233's own count add a fixed weight times the delivered count from 280. Weight $1/2$ gives $5/7$ and weight $1/5$ gives $8/13$. The weights are supplied. Both rules give equal increments on receipts 2 to 3 and 5 to 6. The [repeated signed triple](../LAUNCH.md#a-direct-test-on-one-clock) requires a ratio above $18/5$ on A and above $83/25$ on B if the directed delays repeat. Thus a fit at the middle stop can miss another reading of the same observer.

## Replay

[Records](records.json.gz) · [Native registrations](acquire.py) · [Independent count](check.py)

Run `python3 -IBS check.py` here. The reader combines the opening books with the [previous measurements](../../marks.json.gz), follows local order and matched payments, and checks all registered traces in both directions. Counting source receipts in each causal past of 233 gives the full survey. This works because every delivered credit includes all earlier credits from its writer and each receipt combines both incoming histories. The full opening matters. For instance, 37's credit 16 can reach 233 before any new credit of 37 arrives.

With NumPy and the native compiler, `python3 -IB acquire.py` repeats all eight registrations, checking the earlier payment books, opening and settlement. The choice of reports followed inspection of the signed books. The count survey and the registration checks use the same preparations.
