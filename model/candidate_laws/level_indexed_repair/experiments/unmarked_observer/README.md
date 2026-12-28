# Can observer 0 recognize the medium while a single pulse is still moving?

**Yes, on both enrolled whole-sphere preparations.** Give station 0 one grant of 178 units. On each new notebook entry, it writes one bit: **did I receive a payment, or make one?** The first 155 bits identify every one of the 1,944 enrolled preparations. From that record and an earlier single-release calibration, 0 forecasts the complete six-outlet counts on two subsequent four-unit releases. All **3,888 held outcomes** agree. Every probe exposure gives 0 at least 734 entries. Its forecast is available well before the last entry, after 53–56 increments of its own receipt clock. [Bulk exposures and controls](BULK.md) · [Collider replay · OW-04 and OW-30](https://ldc.floatingpragma.ai/?view=openwave&experiment=unmarked-observer)

The dose follows from an independent calibration. On each seed the one-unit release at 0 returns every enrolled set of paying sides to its starting value after 162 releases. The original held test perturbed the medium with sixteen releases. One grant of 16+162 reaches exactly those same final sides under the terminal-count theorem. It gives 0 a longer record in which to distinguish the alternatives. Native chronological settlement checks both the closing sides and the actual held outcomes. The changed dose can change the books and the locally dated history. The equivalence concerns the door response and subsequent outlet counts. [Original opening and forecast](../three_source/README.md) · [Counting theorem](../../RULE.md)

## What a difference of one entry means

On the seed-1901 sphere, compare the preparations made with 100 grants at 0 and none at 1, or 118 at 0 and four at 1. Observer 0's first **154 paid/received bits** agree, including all 55 receipt-clock increments. On entry 155 of its new book segment it *receives* in the first preparation and *pays* in the second. If the subsequent four-unit exposure funds two units at 0 and one each at 1 and 8, the predicted outlets at 32–37 are **(1,1,0,0,1,1)** and **(1,1,0,1,1,0)** respectively. Outlet 37 records a payment only in the first arm and outlet 35 only in the second. This pair gives a lower bound for this fixed-length binary reader even when its only task is to forecast the final counts.

## A control at the original cost

Give all sixteen units at once. Every prepared receiving bank still reaches the same post-probe paying sides as sixteen separate releases, and the same held counts follow. This time 0 can read exactly the same sequence of doors and five-bit payloads on openings with different four-unit outcomes. Its complete local word stream resolves only 1,891 distinct records across the 1,944 preparations. The stream excludes absolute opening counters and live report timestamps. Delivering more information to the funding observer and generating a longer diagnostic exposure are experimentally different ways to change the instrument. [Single-pulse controls](BULK.md)

## Two local records at the original cost

At the same bulk dose of sixteen, there are exactly two pairs among the 38 working observers whose arriving local door entries distinguish all 1,944 prepared responses: **0 and 17**, or **3 and 8**. For the first pair, 0 needs at most 59 entries and 17 at most 25. Each can recognize its stopping word as soon as the last required entry arrives. Compare those two reports and the original single-release calibration forecasts all 3,888 four-unit results. Delivery of the two reports and a common definition of the start are supplied. The independent local stops use neither a shared time nor silence.

Observers 0 and 9 illustrate how knowing a preparation and predicting an outcome differ. They have only 1,943 distinct joint reports. The two possibilities left by the ambiguous report give the same two future outlet vectors. Detector selection also matters: the first pair chosen on seed 1879, 0 and 7, leaves a real forecast ambiguity on seed 1901. The successful pooled choices were assessed across the enrolled menu; a new opening is a further transfer test. [Two-observer protocols](REPORTERS.md) · [Reporter comparisons and actual attained prefix lengths](reporters-readings.json) · [Native acquisition](reporters_acquire.py) · [All single and pair checks](reporters.py)

## Which assumption can be removed on the earlier sixteen-probe instrument?

On the original apparatus, release sixteen singles at 0, each after its predecessor has cleared. The pulse boundaries are supplied to the actuator. Withhold them from the observer. Let 0 read one bit on **every actual debit or receipt**: “Did I just pay through door 0 or 1?” The two doors are local and are identified on 0's notebook. Across the complete enrolled cohort an identifying prefix occurs by entry 66, within 26 receipt-clock increments. The reader can announce its answer immediately upon reaching a prefix that occurs under only one initial profile. It has no access to the final length, to the sixteen clock increments scored separately, or to when the next entry will arrive. The original remaining probe train and the held source doses must still be carried out as specified for the forecast to apply. [Raw words for 1879](local-1879.json.gz) · [Raw words for 1901](local-1901.json.gz) · [Online reader, native reacquisition and held predictor](local_book.py)

If 0 keeps only incoming door identities, 881 preparations still lack a unique prefix when their last receipt arrives. If it keeps paid/received bits on both debits and receipts, one preparation's entire 66 entries are the first 66 of another's 70, and their held predictions differ. A signal naming the end would tell them apart. The door-specific yes/no question removes that dependence under the serial preparation. It was selected after inspecting binary reductions of the calibration books. The 155-bit bulk result uses the simpler paid/received question under its independently selected period-matched dose. [Reader comparisons and differing forecasts](local-readings.json)

## One extra unit tests transfer to a new preparation

Before the diagnostic, give **one extra unit at station 8** and clear it. Keep the graph, reader, 155-bit dictionary, subsequent grant of 178 and four-unit challenge fixed. All 1,944 altered preparations give a new door-response profile. On every one, observer 0 sees a prefix absent from its original calibration. The first incompatible entry ranges from 18 to 135. The frozen reader therefore returns “unknown” in **1,944 of 1,944** transfer trials. The two held outlet vectors still match their unperturbed values in only 145 cases. This control gives the observer a way to detect when its forecast no longer applies. [Transfer evidence and native witnesses](transfer-summary.json) · [Method](BULK.md)

## Can the repair predict the altered measurements without calibrating on them?

Allow the earlier grant at 8 to have been present or absent, and leave its actual setting hidden from the reader. Use the old 38 local next-door readings for each enrolled opening, the known contacts and the repair rule to calculate the possible diagnostic prefixes and subsequent outlet counts for both branches. No measurements from an altered opening enter that construction. Among all 3,888 possible preparations, **3,886** can be identified by entry 155. The remaining pair has identical paid/received readings through entry 160, including 58 receipts. On entry 161 the model predicts a receipt in one and a debit in the other. Native reacquisition gives exactly those two events. The decoder therefore forecasts both four-unit outlet vectors across all 3,888 openings, **7,776 correct forecasts**. It requires the declared preparation family and its initial door measurements. The detector sees only observer 0's arriving bits. [Forward calculation and the tied pair's local books](model_transfer/README.md)

## What the observer has learned

These are measurements of a **prepared medium and its diagnostic apparatus**. The operator supplies the opening of the local read window, the enrolled preparation menu, the diagnostic funding and the later dose. The single-grant instrument eliminates all intervening probe appointments, and its decision occurs on actual local entries. The time at which the external operator admits the held four-unit test still depends on clearance. No duration is assigned to a silent gap. Transferring these calibrations to initially unknown menus, identifying a freely propagating species and measuring its phase, mass or dispersion remain open.

To check the original serial comparison from this directory, use the candidate's Python, NumPy and native compiler:

```sh
python3 -B local_book.py --acquire 1879
python3 -B local_book.py --acquire 1901
python3 -B local_book.py
```

The last command freezes the prefix decoder on the calibration and reruns all 3,888 native four-unit exposures. The [bulk experiment](BULK.md) gives its separate acquisition and verification commands.
