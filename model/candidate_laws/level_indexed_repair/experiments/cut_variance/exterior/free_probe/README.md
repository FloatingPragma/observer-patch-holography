# Does an exterior probe turn after the source has settled?

On one bounded Level 202 opening, a freely released unit follows the same first 430 payments with and without an earlier grant at home 0. When it reaches observer 941, the two flights separate. Without the grant, 941 pays 846 at its own credit 1656. With the grant, it pays 1040 at credit 1657. The earlier source itself had already passed through 941 and paid 846 once. The probe had yet to visit any of the eight possible funding homes. Both new recipients have dated tickets. [Native records](readings.json) · [Enrolled releases](PLAN.md)

## A local cause for the change of direction

Each working observer retains one unit at clearance. Release one more at one named home and let ordinary service finish. There is exactly one spendable unit in motion until absorption. Each payment therefore identifies the same excess without choosing a lineage where two units meet. The probe is released once on each independent preparation. No further funding or steering occurs. A grant at 0 tests a change of source amount; moving one grant from 0 to 3 amid three other grants tests a change of location.

Each issue advances the payer to its next door in cyclic order. Reconstruct its ready door from its common opening and its locally recorded source payments. Two flights with the same launch have identical paying doors up to their first visit to a home where those ready doors differ. Indeed, every earlier visit on their common path made exactly one identical increment. At the first differing home the two increments accumulated during the common path cancel modulo three. With one source grant at 0, that home's earlier source flight must have paid there a number of times unequal to zero modulo three. This proves which local record can mediate the first deflection. [Door arithmetic](ExitReading.lean) · [Reference service](../../../../service.c)

| Bounded opening and preparation | Different paths, out of 6,426 launches | Different first payment at launch | First difference before source-region contact | Different terminal doors |
|---|---:|---:|---:|---:|
| 1500, move one grant | 7 | 1 | 0 | 2 |
| 1501, move one grant | 566 | 1 | 0 | 0 |
| 1500, add one grant | 1,182 | 140 | 889 | 952 |
| 1501, add one grant | 672 | 61 | 655 | 652 |

Each row forecasts the complete flight from **every working launch site** using the earlier source books and the registered service. A changed path means at least one different outgoing door. Contact means that a payer on the common prefix up to and including the fork lies in the eight-home source region. Among the 889 and 655 before-contact forks, 889 and 654 respectively lead to two distinct working neighbours. The remaining comparison includes the absorber. Moving the grant changes the ready door at 0 alone on both openings. This accounts for the absence of any before-contact response to that relocation.

The new native runs check selected forecasts with every ordinary working issue and receipt, including both clocks, side, absolute ordinal and payload. The final absorbing issue has one recorded endpoint. For example, observer 6301 lies 48 working links from the closest funding home. Without the extra source, a release there pays 6052 at 6301's credit 133. After the source has made one payment there, the release pays 6068 at credit 134. Both flights still exit through the same terminal door. On the other opening, 941 lies 19 links from the source region and both the outgoing direction and the final door change. A door-link count describes the protocol's connections. Its conversion to physical radius requires a separate ruler. [All-launch forecasts](forecasts.json) · [Complete local books for the native trials](flights.json.gz)

## Which terminal reading is protected?

Let *s* and *h* denote the exit doors of the source and probe when each flies alone from the common cleared opening. Let *hs* be the probe's exit after the source, and *sh* the source's exit after the probe. The two serial preparations admit the same total at every home and finish at clearance. Therefore the complete-count theorem gives equal cumulative issue counts on each door. In particular the two terminal multisets obey {*s*, *hs*} = {*h*, *sh*}. If *hs* differs from *h*, the first member on the left must be *h*. Cancelling it then gives *hs* = *sh*. Thus different isolated exit doors suffice to predict both terminal outcomes of the two-grant test using only the isolated readings. No initial field, detector strength or distance fit is needed for this consequence. [Complete-count theorem](../../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean#L503) · [Exit implication](ExitReading.lean)

On 1500, exactly 952 isolated releases share the source's terminal door. On 1501 the number is 652. Every one of these launches changes its final door when the source is added. This additional pattern is an experimental finding for these menus. The multiset implication alone allows a common isolated exit to repeat. Reversing the order of the two real grants in the selected native trials verifies the entire door-count equality.

Across 26,980 further comparisons, distinct isolated exits protected every one of 22,807 terminal readings. All 4,173 common exits changed in that sample. A separate exhaustive survey on six whole Level 0 and 1 openings found **40 repeats among 60,684 pairs of distinct launchers with a common isolated exit**. In one native Level 1 case, 147's isolated probe reaches door (156,1) in four transfers. After 122's source flight it takes 542 transfers and reaches the same door. Observer 156 can distinguish the paid excursions in its journal even when reporting the same exit. [Independent holdout](exit_holdout/README.md) · [Whole-screen counterexamples and two-order receipts](exit_criterion/README.md)

## Is the first changed step inward?

Restrict to distinct working payees before source-region contact, with at least one common preceding transfer. First compare the shortest number of working links from each new payee to the funded home 0. Every included launch gets equal weight. [Directional follow-up](direction_plan.md)

| Opening | New payee closer to 0 | Same depth | Further from 0 | Change in total link depth |
|---|---:|---:|---:|---:|
| 1500 | 462 | 216 | 75 | −774 |
| 1501 | 103 | 53 | 440 | +674 |

Counting each distinct fork site once gives 25 inward, 20 equal and 11 outward on 1500, versus 4, 10 and 11 on 1501. Both releases start in the same location within each comparison. The native follow-ups verify at least one example of each sign on both openings.

A common increasing conversion from link depth to radius could still give the same sign of **mean** change on both openings. The readings tell us how uneven that conversion would have to be. Write *cₖ* for the change in the number of endpoints at depth at least *k*, and *dₖ* for the positive increase in the radius calibration between depths *k*−1 and *k*. The change in total radius equals the sum of *cₖdₖ*. On 1501 the positive counts sum to 877 and the magnitudes of the negative counts to 203. A strictly inward mean on both openings requires max(*dₖ*)/min(*dₖ*) > **877/203 ≈ 4.32**. This infimum is sharp: put the large increments on the negative layers of 1501. At the threshold its own shift is zero, while the 1500 shift is already strictly inward. The corresponding sharp threshold for a strictly outward mean on both is **923/149 ≈ 6.19**. If site radii are freely assigned without any depth constraint, all the individual inequalities are acyclic even across both openings. The archived ranks fit those comparisons; they were chosen using the outcomes. [Layer counts, witnesses and rank fits](directions.json) · [Verifier](direction.py)

**Gravity standing.** The observers measure an exterior response to a previously released source with a specific calibrated cause in their own books. Inferring a gravitational acceleration would require the probe's initial velocity, the physical radii of the alternative endpoints at matched elapsed times, and an independently weighed source. The two openings give opposite signs for the mean using uniform link lengths. They leave a common physical geometry to establish. The one-unit source already left a local payment at every first changed payer, so this comparison supplies a concrete service-based explanation for the observed turns.

Run `python3 -I -S -B survey.py`, `python3 -I -S -B direction.py` and `python3 -I -S -B read.py` to reproduce the enumeration and check the native books. Run `python3 -I -B acquire.py` to reacquire the selected flights and reversed releases. The first two readers use the published opening and source journals. The third independently traces the actual probe payments.
