# Can a delay at 23 defeat a time bound at 10?

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** Yes. On the [late choice at entry 114](RELAY_DELAY.md) even exact repetition of every flight time and the timing at 38 permits the extra triple at 10 to take **33** while the proposed upper bound is **28**. One local decision at 23 suffices. A separate test of how early the choice can affect the outside gives a replacement bound. With two extra units the decisive payment itself ends the service.

[Replay](registration.py) · [Recorded trials](delay_trials.json.gz) · [Acquisition](acquire_delay.py)

## A local waiting rule

Use reversed priority, shift, route and command zero, thresholds 113 and 118. After first clearance give 10 an extra 66 units. At the end of its service at entry 114, give it 37 more in H or none in L. Take both arms up to the next clearance. Count local entries from one after the first clearance and match payments by directed ordinal. Let Q be 10's duration in L from entry 114 to the next receipt, entry 115. In H let $\tau$ be 10's duration from 114 to the completion of the extra triple at 117.

Here are possible dates in common comparison units, with zero at receipt 24 of 10 in each arm. They are proposed instrument readings. Every internal payment takes 0.0001 to reach the recipient. Register it immediately except on payment 6 from 38 to 23. On that arrival, if 23 has received payment 31 from 10, **hold registration for 43**. This rule uses the same local information in both arms.

| Reading | L | H |
|---|---:|---:|
| 10 completes entry 114 | 12 | 12 |
| 10 sends payment 31 to 23 | 70 | 34 |
| 10 completes the extra triple | absent | 45 |
| 38 sends payment 6 to 23 | 34.9998 | 34.9998 |
| Its arrival at the entrance of 23 | 34.9999 | 34.9999 |
| Its registration at 23 | 34.9999 | 77.9999 |
| 23 sends payment 14 to 10 | 39.9999 | 72.9999 |
| 10 registers receipt 25 | 40 | 73 |

In H the trigger at 23 arrives at 34.0001, before the return reaches the entrance. In L it arrives at 70.0001. No advance knowledge of the choice is needed. The [two margins at 23](RELAY_DELAY.md#what-one-local-timer-predicts-for-another) are both 5. The duration at 38 is 33.9998 in both arms. In both, 10 spends 12 up to the decision and 28 from the last completed triple until receipt 25. Thus $\tau=33>28=Q$. The entire change of the round trip measured at 23 comes from registration.

The replay extends these assignments to every local entry, matching the dates of all 230 dispatches with common recursive histories. It checks the strict orders and every internal flight. The assignment illustrates a causal waiting rule on the matched payment graph. It supplies no spatial positions or spherical gravitational fit. A direct test at 23 would mark the entrance and registration separately for payment 6 and compare their separation across the two arms. A lower limit on travel time alone cannot bound added waiting.

## How early can the choice affect 23?

A second test can dispense with the repeated travel and registration delays. Use the same initiating event at 10 in both arms. Compare durations from there in the same units of 10. Require the following conditions.

1. Match the exterior preparation, clocks and independent inputs, including noise, across the two arms. Until a change can propagate from the choice, the same exterior inputs must give the same registrations. Count changes to the timing or absence of a signal as possible influences. A controller told the choice separately fails this condition.
2. Establish a lower bound S on the duration at 10 before **any difference between the arms** can leave the protected apparatus. Include all outlets, power and timing channels. Compare both crossings at 10 itself or use a matched causal cut at the boundary calibrated to 10. The cut must cover every route before 23 on the outward path. In L, 23's entry 81 and subsequent dispatch must be outside it, with the dispatch reaching the boundary by receipt 25. Require causal propagation, also on the return. The comparisons use a matched causal exterior for the duration of the test.

Suppose $S>Q$. Up to the dispatch reaching that boundary in L, the choice could have had no effect on the preceding registration at 23. In L the next registration at entry 81 there is from 38. It would have to be from 38 in the other arm too. In H it is from 10. Thus $S\le Q$. This argument uses a shared causal past for the registrations under test. Equal marginal frequencies with unrelated random draws would not certify the comparison.

If no difference can escape earlier than $\delta$ before service completion, use $S=\max(0,\tau-\delta)$. Then
$$
 \boxed{\tau\le Q+\delta.}
$$
Test the lead by independently monitoring the first outgoing differences relative to the service completion, including possible advance instructions. An upper bound also requires an independent reason that the monitored channels exhaust the possible paths. The [kernel's half-service commit](../../SPEC.md#opening-and-service) gives no such guarantee about physical release. In the example a dispatch to 23 leaves 11 units before completion. Its sender also pays 3 earlier.

## Two units put the second payment at a completed stop

Repeat against L with **two** extra units at 114. Call this arm J. The extra payments go to 3 and 23. Starting at balance 3, 10 reaches balance 1 at entry 116 with no intervening receipt. This ends the service. At 23 the next registration at entry 81 is again from 10. The preceding argument gives the same bound for J's duration from 114 to 116, with the lead bound established on J against L. In particular the payment at 116 has no later collector issue in this service. The payment to 3 at 115 and other possible channels need checking.

A fixed question distinguishes the two stops even though both balances are odd. On separate copies mark the completed service boundary just after the admission at 114 or after the service ending at 116. Hold further grants until clearance. **Does 23 receive anything more from 10 before clearance?** At the first stop it has 79 entries and will receive one such payment, number 31. At the second stop it has registered that payment in the receiving part of the same half-service and will receive no more. The replay verifies the first cut and the signed continuation. The second cut follows from the service rule and the matched ordinal. No additional run with an intervening measurement is assumed. A negative answer requires certified clearance.

This distinguishes two scheduled cuts on these books. A physical test needs a fixed instrument on independently stopped copies, no date or cut label supplied as an answer key, and the same predictions for the undisturbed samples. The local binary question at 10 is whether the balance exceeds one. The reply from 23 checks its labels here. A later registration at 23 need not coincide with the issue at 10 in physical time. If the detector requires that registration, bound its additional delay separately and include any remote memory in the energy account. Test whether the apparatus and all participating controls belong to the weighed source.

### Check one exit at 3

Enclose 3 with 10, leaving 23 outside. Check that 3's first issue after the decision, 3[70] to 8, has the **same complete outward signal, including its timing**, in L and J. Assume payments can first affect the exterior at their postings, there are no other channels, and the exterior comparison above holds. Follow the signed records of 3 from entry 70.

| Arm | 70 | 71 | 72 | 73 | 74 | 75 | 76 |
|---|---|---|---|---|---|---|---|
| L | −8 | +10 | −10 | +8 | −42 | | |
| J | −8 | +10 | −10 | +10 | −42 | +8 | −8 |

The first issue to 3 by 10 and the reply at 3[72] are internal. In L the next exit from 3 follows its receipt of 10[116], itself later than receipt 25 at 10. In J every subsequent exit from 3 follows its receipt of 10[120], later than the second stop. The first exit from 10 in J is 10[116] to 23. There is no exit from 10 in L before receipt 25.

If J took longer than Q, **all** outward signals through Q would agree. The reply to 10 in L is already back by Q. The matched exterior must then have registered the same payer at 23[81] in J. The books contradict this. Thus the two-payment duration is at most Q under the stated checks. No constant travel time, registration time or common rate per payment is needed. An earlier possible discrepancy in the outgoing signal would reopen the test.

Entry 70 precedes the next registration at 3 in both trials. Its agreement in time would follow for a deterministic responder driven only by its matched registered past with the same initial clock. If an unregistered arrival or a power change can affect it, check the timing separately. Payment identities alone cannot certify this condition.

## A conditional release comparison

In J the first clearance after the choice leaves 40 with only 14 receipts in this segment. Then give the remaining 35 units to 10. This continuation is recorded. Between 40's successive receipts numbered $1,4,7,\ldots,22$ the paths through 23 to 10 and back enclose these windows at 10,

$$
 (7,28),\ (33,55),\ (60,82),\ (91,105),\
 (111,132),\ (139,159),\ (170,183).
$$

The fifth encloses the two stops. Keep the [stationary, spherical and pilot premises](FALL.md#the-physical-premises) throughout, **including the intervening clearance and funding**. A changing exterior or work entering from an unweighed reservoir can invalidate the inference. Use a calibrated conversion from 10's durations to 40's stationary units. Let T be 40's duration from receipt 1 to 22. Let U be an upper bound on $Q+\delta$ in those units including conversion errors.

Suppose the two certain answers come from one fixed [autonomous quantum instrument](RESETS.md#the-physical-comparison) whose mean excitation E satisfies $\eta G_{\rm N}E\le Z$ for known positive coverage $\eta$. For the interval t beginning just after admission and ending at the second stop, require $0<t\le U$ and that both samples lie inside the fifth window. Then $Et\ge\pi\hbar/2$. As in the [single-flip release prediction](RELAY_DELAY.md#a-conditional-prediction-for-release-at-19), $T\ge14D+t$ for radial crossing time D and $gD^2\ge2Z/3$ for the initial inward acceleration of a released probe at 19. Hence in light-speed units

$$
 X=\min(T/3,U),\qquad
 g\ \ge\ \frac{196\pi\eta G_{\rm N}\hbar}{3X(T-X)^2}.
$$

For an extra detector delay bounded by h in 40's units, increase U by h and verify that the later sample lies in the same window. The timing test sharpens the prediction only for $U<T/3$. The records identify the stops and the causal paths. The lead, instrument, coverage, physical clock and geometry remain open. Run `python3 -IBS registration.py` here to check the records and the waiting control.
