# One local purchase tells 4300 what two other observers already recorded

**2a and 2b · OW-26 and OW-27.** As soon as 4300 has received once, issued once and seen **one more posting**, it can tell which of two things happened before that first receipt on the same trial. Either 5170 had reached credit 218 and 4720 had reached credit 332, or **neither** had received even once since the release. The test takes one extra unit at 4300. It works for all 504 eligible releases. No clock translation or report sent after the trigger is required.

[Native acquisition](acquire_first.py) · [Recorded answers](first_response.json.gz) · [Exact replay](first_response.py) · [Original paths](common_rates.json.gz) · [Proposed duration test](SPLIT_SCAN.md)

## Ask once at 4300

Use bounded Level 202, seed 1477, placement zero, stock one, joint clearance of 8192 at 732 and 2124. Let W = 4300, A = 5170 and B = 4720. Their starting credits are 370, 215 and 329 respectively. On a fresh copy release a single grant anywhere active other than these three workers. Reserve a unit for W. Start the test on **its first new receipt**. For the 6,423 possible launch workers the reader follows the registered payment rule to clearance. Exactly 504 reach W. All are in the earlier [520-path book](COMMON_RATES.md). We give no verdict by silence on the others.

1. At credit 371 remember the payer.
2. Let W issue once. At the committed cut after this payment, including delivery to 4511, admit the reserved unit at W.
3. If the next posting is a **receipt**, or if the remembered payer was **4511**, predict that A and B had already recorded at least three new receipts each before credit 371 at W. Otherwise predict zero at both.

Count new receipts up to but excluding W's first receipt. The unique paid chain up to this cut orders them. The table groups by what W sees. Numbers in parentheses give the release counts.

| Payer at 371 | Next posting after funding | New receipts at A and B before 371 | Steps to W's next receipt on an untouched copy |
|---|---|---|---:|
| 4095 | Receipt from 4511 | (3,3) on 162 and (3,4) on 3 | 2 |
| 4511 | Issue to 4097 | (3,3) on 10 and (4,3) on 10 | 12 |
| 4095 | Issue to 4097 | (0,0) on 302 | 48 |
| 4097 | Issue to 4097 | (0,0) on 17 | 48 |

This is a finite result on the stated preparation and grant family. W needs no launch label. A and B can check the prediction by comparing the originals on the common prefix. Their earlier readings are unaffected by the later purchase. The last column describes a different continuation, which can be checked on matched copies.

## Why the next posting answers

Before funding, only the original unit can move. The settled workers each keep one unit, so the unique surplus follows one directed payment at a time. W's first issue goes to 4511. After the cut that worker can pay next. W cannot issue in the same half-visit. If 4511 sends back, W records the receipt first. Otherwise W still holds its reserved surplus and issues through the next door on its following service. By the [two-lane rule](../../../RULE.md) no other receipt can intervene. Consequently a receipt as the next posting is equivalent to an immediate return along the untouched route. This is a consequence of the order of service and the observer's extra purchase. No visit duration enters the deduction.

The remaining implication is exhaustive. Reconstruct each untouched path from the initial hands and issue counts. Group by first payer and immediate return. Count A and B receipts on the prefix, and check the six entries including the two exceptions to exactly three at each station. The acquisition separately checks native credits at the funding cut. The only additional receipt since 371 was at 4511. Both priority orders and both traversal orders give the table above, **2,016** triggered continuations in total. All observed next postings are real. No upper bound on how long an observer should wait enters the decision.

The rule was identified after examining the pair 3892 and 3894 and the 21 matched releases below. The full check includes the other 483. The classification of the longer paths uses the archive. No statistical extrapolation to a different opening is made.

## A duration fraction on 467 releases

Keep first payer 4095. On the untouched copies W receives from 4095, 4511 and 4097 in order in all 467 cases. Let U run from credit 371 to 372, and T from 372 to 373. These are **different endpoints** from the [three-mark test](SPLIT_SCAN.md).

* The receipt answer forecasts the two payments from W to 4511 and back. The issue answer forecasts exactly that route with a closed 46-payment excursion inserted at 4511. The excursion includes **three receipts each** at A and B, where the short gap contains none. The exact ordered list repeats in all 302 long cases.
* In either case T is W to 4097 and back. Therefore, if each directed payment takes its own fixed positive time including waits, up to an arbitrary multiplier per release, the long group must give **a smaller $T/(T+U)$ than the short group**, constant within each. The two local nominal credit gaps alone give one half in both.

The [three binary averages](SPLIT_SCAN.md#predict-a-third-probability) test that fraction on the untouched copies without a calibrated frequency. The general integral identity applies whenever the two separate means differ. On a sharp free three-level clock both gaps here equal $b$ modulo three. In the notation of the [contrast proof](SPLIT_SCAN.md#which-clock-supplies-contrast), the integral of the oscillatory part from zero to U is K, and the integral to $U+T$ is $-K$. Thus the separate means are $1/3+K/U$ and $1/3-2K/T$ with nonzero K before readout errors. The binary response, exposure control and positive time per directed payment are extra hypotheses. The physical fraction has yet to be measured.

On 3892 and 3894 one can instead retain the original marks **371, 373 and 374**. There the receipt answer identifies 3892 and forecasts a fraction above 2/3 under the 4720 hypothesis. The issue answer identifies 3894 and forecasts below 8/21. These forecasts use the original unperturbed records. Funding changes the path.

## Without changing any payment

**One extra observer suffices.** On the original untouched trial ask 4511 for the payer at credit **317**, its first new receipt. A launch at 4511 is an issue and does not count. On all 185 prior triples it reports **4726**. On all 319 empty pairs it reports **4300**. In the first case 317 precedes W's 371. In the second it is the delivery of W's very next payment after 371. This prefix through the issue is preserved in the funded experiment. On comparing records, 4511 can therefore predict the same earlier reading without a reserve or feedback. The reader checks the directed originals on all 504 paths, using the [native archive](acquire_common_rates.py).

To recover the entire gap class without intervention, combine this one report with W's first payer. A report of 4300 gives 48. A report of 4726 gives 12 if W's payer was 4511 and 2 otherwise. This offers a passive comparison on the very copies used for the proposed clock test. It requires access to 4511's book. The original data available within W alone need not contain that report.

## Two controls without feedback

Among the [43 monitored releases](RELAY_PAIR.md) take the 21 with exactly the same complete untreated signed history and received packets at W as 3892 on both priorities. Sixteen give the receipt answer and five the issue answer. Even the full unperturbed private data at W cannot determine the earlier A and B reading on this set. One extra unit is minimal with those local inputs and the specified intervention resource.

Admit that unit **at launch** instead, together with the original grant. W issues first. The first new payer is 4511 on all sixteen and 4095 on all five. Thus feedback is dispensable for identifying the group on matched preparations. Only the later purchase preserves the original prefix through 371 for a same-trial claim.

At **4720** the same control has a different outcome. Preload one unit there on releases 3142, 5873, 6114 and 3323. The eighth posting separates 3142 and 5873, by payers 4505 and 4509. But 3142 and 6114, with opposite untreated orders, give identical complete 13-posting books. The [credit 333 purchase](PAID_RETURN.md#second-question-using-the-fifth-payer) separates them. These are comparisons of local signed postings, with the launch holdings changed in the controls.

Run **python3 -IBS first_response.py** for the offline reader and **python3 -IB acquire_first.py** in the model environment for the native replay.
