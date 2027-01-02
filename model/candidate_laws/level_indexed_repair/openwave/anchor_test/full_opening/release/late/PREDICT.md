# A different observer predicts W's answer after a late choice

**2a and 2b · Whole Level 0 opening 5007 · bid 3.** Give W three units. Later, donor 0 can change the outcome that W records at receipt 89. Observer **11** can predict that outcome on both branches. Its test uses the signs of two contacts immediately preceding a particular payment. The [earlier test at 13](../early/PAST.md) fails when donor 0 admits just one more unit.

[Late trials](books.json.gz) · [Acquisition](acquire.py) · [Reader](predict.py) · [Earlier trials](../whole/README.md)

## The reading

After clearance give one unit at 25 and one at 3, clearing each in turn. Give 96 each at 0 and 1 together. Keep all contact ordinals local and count from this release. At worker 35, W, choose a starting contact and admit three units. After the 300th issue of each donor that donor receives its designated further amount. A zero amount leaves that book unfunded by the additional operation. The first 25 starting contacts under comparison are [R25 through R37](../early/ISSUES.md). The archive also includes later interventions for delayed questions.

At the **73rd payment from 11 to 14**, report one if the immediately preceding intake at 11 contains just one receipt. The entry right before this payment is a receipt in every tested trial. Thus the test asks whether the entry two places before the payment is an issue. Make the same test at 13 on its 59th payment to 22. At W record one if **receipt 89 has company**, meaning at least one other receipt shares its intake before the closing issue. The prediction is exactly the bit at 11.

| Extra at 0 | Extra at 1 | 13 reports | 11 reports | W records | Trials |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 1 | 1 | 64 |
| 0 | 1 | 1 | 1 | 1 | 50 |
| 1 | 0 | 1 | 0 | 0 | 50 |
| 1 | 1 | 1 | 0 | 0 | 50 |
| 6 | 6 | 0 | 0 | 0 | 64 |
| 12 | 12 | 0 | 0 | 0 | 16 |

Both intake priorities are included. The first five settings each cover the same 25 positions at W under both priorities. The final column counts all available arms per setting. The forecast at 11 was found by tracing the differences in these books. All 294 comparisons here are retrospective.

## From one choice to the next, and back

The path can be checked using only the two sides of each payment. At an issue match the corresponding receipt by its ordinal on that directed link. A later local entry follows an earlier one. Use the same priority convention throughout each trial.

1. From W's trigger take the first subsequent payment to 22. At each arrival take the next payment on the route **22 → 13 → 14 → 11 → 0**. When that receipt is recorded at 0 its issue count is between 117 and 174. Hence the probe at W precedes the decision at 0 in the order established by the books.
2. Before 11 makes its report take the latest receipt there from 0. With no further admission at 0 this is payment 104 from 0 to 11, donor issue 311. With a positive further admission at 0 in the table it is payment 105, donor issue 314. In each case the decision at issue 300 comes first.
3. From the report at 11 follow the four payments below. At each intermediate observer the matched receipt precedes the next named issue. The last reaches W at entry 178, its 88th receipt.

| Payer | Receiver | Ordinal on that link |
|---:|---:|---:|
| 11 | 14 | 73 |
| 14 | 13 | 58 |
| 13 | 22 | 59 |
| 22 | W | 44 |

Thus the prediction uses an observation after the late choice at 0 and before W's 89th receipt. The comparison establishes precedence. It does not show that the payments send a message carrying the computed bit to W, that the influence takes this route exclusively, or how long it takes.

**When the distinction first becomes available in the signed past.** On each of the 25 common starts use the arm with no further funding as a reference. Against each arm with a positive addition at 0 the [greatest common predecessor calculation](../early/PAST.md#the-first-difference-at-w) ends at W entry 177. W's own compact prefix agrees for 179 entries in ordinary priority and 180 in reversed priority. Thus entry 178 is the first W contact at which a comparison of the signed past can separate these branches. Against the extra unit at 1 alone the common past ends at W entry 179 and W's book agrees for 199 entries. The answer at 89 stays unchanged. These prefix bounds concern compact payment records. Donors know their own additional admissions directly.

## Does the probe itself matter?

Use the earlier 96 and 102 preparations with no later donor admission. On both intake priorities compare the undisturbed release and doses one or two at R30 or R36 with three units at each of R25 through R42 on separate copies. Across these 92 records, 11 reports one for 96 and zero for 102 independently of W's dose. W's receipt 89 has company exactly when **11 reports one and the dose is three**. The bit at 11 alone cannot explain the answer across changes of W's intervention.

The late trials therefore test an assumption about the clock interpretation. A predictor using the records up to W's trigger must include the future funding condition or predict separately for each choice. The records permit an influence from outside W after that trigger. They give no identification of the energy of this process with an excitation at rest at W.

Run **python3 -IBS predict.py** here to verify the forecasts, paths, common pasts and earlier dose controls.
