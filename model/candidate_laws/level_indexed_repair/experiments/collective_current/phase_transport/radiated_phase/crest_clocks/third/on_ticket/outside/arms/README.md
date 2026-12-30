# Two groups time the same releases

[Two receipt clocks](ACTIVE.md) put all 298 consecutive answers in the predicted slots at 1945. A four-value counter permits equal flight time on that apparatus. On the [ordinary train](RECEIPTS.md), a proposed receipt ratio failed in all six transfer trials.

[Seventeen first deliveries](CEILING.md) fit between two pilot receipts at 62737. A single change of clock units can reconcile the selected work and waiting constraints only below a calculable limit.

[Two ordinary pilot clocks](TOGETHER.md) stay within one tick for 485 ticks on the six-unit Level 202 patch. The comparison works in both directions without constant travel times.

[Three neighbours count up to four units](INPUTS.md) after changing the first door at 8 defeats both remote pilot counters. The new comparison needs no label on the input.

[Two separately funded clocks](COUNTERS.md) agree on one, two or three pilot payments for every choice of starting doors on their Level 202 preparation. The proof uses the first intake carrying each message and allows a second copy in that intake.

Two waves of fresh messages give [twelve observers a common return interval](CYCLE.md) if delivery times survive order changes and repetition. The [first three messages at observer 0](THREE_DATES.md) and [36 complete-sphere circuits](REVERSALS.md) test the competing claim that each new receipt measures a positive time step.

On seven complete Level 0 openings, [paired returns](CIRCUITS.md) rule out converting reciprocal work length to travel time at one speed with a fixed delay per station. The exclusion holds at every positive integer dose.

[Four independent switches](FOUR.md) test the optical price on first deliveries alone. The bound on a common price needs no repeated passage delays.

[Three clocks date new messages](MESSAGES.md). Five contacts around the writers suffice for the tested first arrivals. A delayed departure can change the reading by two beats along the same route.

[Two local observers](RETURN.md) alternate witnesses to count uninterrupted returns on ordinary traffic. Changing one starting hand breaks the prediction of which clock will run.

[Applying the clocks to five first deliveries](FLIGHT.md) recovers a limit on the cost in time per unit of work without treating successive receipts as equally spaced.

**One gap takes twice as many return steps as another, even though the source writes exactly the same six new entries.** Two groups of 25 observers recover that difference separately. Under a repeatability assumption on individual passages, both groups also force a duration ratio of two. Allowing a different response on each visit removes the duration inference.

This is level-indexed repair v0.1 on bounded Level 202 windows. The final law remains open. [Plan](PLAN.md) · [Unmarked books](panels.json.gz) · [Native replay](acquire.py) · [P's predictions](predict.py) · [Comparison](read.py)

## 2a · What the clocks see

F (62737) receives from 62832 then P (63112) and pays P then R (62742). F announces the two payment ordinals whenever exactly that sequence of receipts and issues occurs. No mark or extra funding enters the run. The two groups use the first gap between announcements as their reference. Their interiors are disjoint. They share the source, the announcement rule and the preparation.

On traffic radius 64 in window 71 compare payments 1 to 2 with payments 198 to 199. The numbers refer to the outgoing lane from F to each listener. Consecutive receipts form an intake. Count changes after the starting mark through the ending mark.

| Reader | First gap | Later gap |
| --- | ---: | ---: |
| F, entries after paying R | 6 | 6 |
| F, intake starts | 2 | 2 |
| P, total receipts | 3 | 3 |
| R, total receipts | 3 | 3 |
| P, intake starts | 2 | 3 |
| R, intake starts | 2 | 2 |
| P group, signed passages | 4 | 8 |
| R group, signed passages | 4 | 8 |

In both cases F's six entries are receipt from R, issue to 62832, receipts from 62832 and P, issues to P and R. An even stronger control compares payments 66 to 67 and 199 to 200. The last **15 entries** through the start agree and the same six follow. Both groups still obtain four and eight. A stationary clock adding an increment from just the preceding 15 entries and the new entry cannot reproduce both intervals. A longer memory or a report from another observer remains possible.

With only the inner 19 books on each side, both groups still count eight. Only P forces the ratio of two under the delay assumption. Adding six more books on R's side supplies the missing comparisons.

## 2b · Predictions with R's books withheld

[Build the panels](PLAN.md) around the three neighbours of F. Use ordinary service and the stripe opening on the [blank train](../PLAN.md). The group chosen at P gets the payment ordinals and its own records. For every interval whose ratio to the opening it can prove, predict the signed count at R divided by R's opening count. The [forecast digest](predict.py) covers all eight fresh runs before the comparison. The books had already been acquired. The holdout is by reader. The discovery window contributes no test cases.

Of 6,107 possible gaps beyond calibration, P predicted **1,546**. All had connected paths at R and all counts matched. On **905** of them R's own circuits also forced the ratio for every allowed delay table. On 641 the signed count agreed while R's circuits left the ratio open. No timing inference is needed to compare the signed counts.

| Radius, window | Announcements | P predictions | Both force ratio | Receipt count misses among predictions | Misses among ratios both force |
| --- | ---: | ---: | ---: | ---: | ---: |
| 46, 49 | 19 | 71 | 51 | 14 | 0 |
| 46, 53 | 22 | 90 | 51 | 33 | 0 |
| 54, 57 | 29 | 148 | 100 | 65 | 17 |
| 54, 61 | 32 | 163 | 83 | 80 | 0 |
| 62, 65 | 43 | 251 | 143 | 143 | 49 |
| 62, 69 | 45 | 217 | 127 | 109 | 33 |
| 66, 69 | 56 | 304 | 176 | 183 | 72 |
| 66, 73 | 53 | 302 | 174 | 181 | 70 |

The control predicts one opening interval per receipt from F. It misses **808** count ratios and **241** of the ratios forced by both groups. The doubled interval with the opening's identical six F entries repeats at payments 193 to 194, 198 to 199 and 201 to 202 in the last three windows. Many comparisons reuse the same payments. Counts describe a finite menu, with no estimate of success on other preparations.

## Why the inference works

Use the [individual payment construction](../../../../../../../flight_clocks/contact_clocks/widths/wire/PROOF.md). Match each directed payment by ordinal. At a station link each receipt in an intake to each immediate issue that follows. The opening leaves each enrolled station at least one unit. An intake forces an issue at the next opportunity. The first three issues, or all if fewer, are immediate. Ignore any later issues for that intake while retaining their lane ordinals.

A forward link contributes +1 and a backward comparison −1. Backward comparison uses the finished books. The [reader](interval.py) checks that every circuit sums to zero, so every path between the same tickets gives the same signed count. Agreement across groups has a structural explanation. A passage advances one half-service. Both announcements start in the same issuing visit on each occasion. Thus either connected path spans the same difference in visits. This proves an identity of record counts. No service timestamps enter the reader or supply physical time.

**Additional assumption for duration.** Date individual payments at issue. Give each passage a positive delay D depending on the station, the complete ordered intake and immediate issue lists, and the selected positions in both. Within one group and preparation, repeat these delays on identical passages. This permits direction, loading and order effects. It excludes drift and dependence on earlier history at fixed arguments. Handling and transit remain combined.

Write each path as a signed vector of passage counts by type. Closed paths give rows C with C D = 0. For a test path x with signed sum n and opening path y with sum m, the ratio is forced if

$$m x - n y \in \operatorname{rowspan}(C).$$

Indeed every allowed delay table then gives the same ratio n/m. The test is exact for these equations. A constant positive delay solves every circuit. If the vector lies outside the span, a perturbation in the null space changes the ratio while preserving the equations and, for small enough amplitude, positivity. Each component admits dates by integration along a tree. We require a positive opening interval. Only the passage equations enter this test. No sub-intake separation in time is assumed.

If a passage can also depend on its ticket number, start with constant unit delays and compress the eight-step interval to four by halving the slope of the date map inside it. Leave slope one elsewhere, keeping the map continuous. The earlier reference stays unchanged and every forward delay stays positive. All recorded orders are preserved. This control explains why even two agreeing clocks leave the physical identification open.

The earlier [constant-rate test](../PAIR.md) checked order alone. These new readings challenge a uniform receipt clock if the repeatability assumption holds. They supply neither a clock comparison under free motion nor an energy standard.

Run `python -IBS predict.py` and `python -IBS read.py` here. With native dependencies, `python -IB acquire.py` reproduces all nine settled panels. Archive SHA-256 `57701b9d7494d120948629834c6596ad20c7b9ac4134ee8223b1f09a8b3ba59e`.
