# Four equal, positive changes at observer 7

The [separate clocks at 52 and 73](PEER_SEPARATE.md) measure the same change with different listeners and no purchase during flight.

**A comparison of two releases determines which way the clock changes.** Use level-indexed repair v0.1, the bounded Level 202 q97 account with seed 1477. At 7 mark the second and third receipts from 16 after release. With both arms at setting i call the interval between those marks D(i). The apparatus has five settings from 5 through 9. On the routes through 67, through 69 and with the detour at 96, the records imply

\[
D(i)=D(5)+(i-5)g,\qquad g>0.
\]

This is an interval comparison, including the response of the apparatus. It requires the repeatability rule below and a controller that releases grants in response to specific receipts. Observer 7 cannot read g alone. The comparison gives neither D(5) in units of g nor g in seconds. Proper time, particle identity, rest mass and the final law remain open.

## 2b · Which memories can affect the clock?

Match payments by payer, recipient and occurrence. Use the same [local passage delays](PEER_CLOCK.md#2b--what-earns-a-number) as before, now allowing **every issue and receipt in order** before the starting receipt at one end and before the finishing receipt at the other. The histories start at the common preparation cut on each copy. The ordered intake at each end and the destination, issue count and position are still part of the comparison. Two occurrences with that whole description must have the same delay. We assume this for the recorded door and payer journals. Earlier preparation history, extra messages and uncontrolled drift could break it.

The signed sum of the delays around any closed path vanishes. The [calculation](peer_steps.py) uses 41 sites and leaves 3 out of all timing paths because the controller can intervene there. It never gives two receipts in a joint intake the same date. Strict assignments exist for all the local orders, including the payment that must follow each trigger. The labels used to check existence supply no elapsed time.

## 1 and 2a · Closing the missing comparison

On the 60 original releases through 67, three changes agreed. The change from 7 to 8 was still free in the circuit equations. We [predicted two meetings](PEER_STEP_PLAN.md) by removing one return on the other arm. At 14 pay 31 first. Against this shorter arm at 4 we obtained the following opening entries with both triggers.

| Setting at 33 | Observer | First entries |
|---:|---:|---|
| 7 | 35 | Hear 18 and 52, pay 52 then 56 |
| 8 | 52 | Hear 33, pay 79, hear 35 and 79, pay 35 then 33 |

All four times 16 heard 29, paid 7 and heard 33 at entries 12 to 14. Either pair of new releases with a common trigger supplies the missing equation. No single one does. An [independent check](../../../../test_clocked_target.py) cancels the coefficients of every delay explicitly using ten late releases through 67 and compares the four changes on the early detour through 96.

**What transfers.** Use only the 60 releases through 67 and the four shorter ones to set the instrument. For unequal settings, distinguish 33 first, joint intake and 29 first at 16. Each order has its own baseline at 5. Relative to that baseline every increase of the smaller setting by one adds g within the same order. This calculation covers all 60 settings through 69 and all 60 with the detour. The [interference on the short route](PEER_CLOCK.md#2a--what-the-listeners-tell-each-other) leaves 56 of 60 supported using the actual order. Late 8/9 has the joint baseline. Adding the late 8/8 comparison retrospectively also resolves 9/8 and 10/8. Late 9/9 and 10/9 have disconnected endpoints. The three baselines need not agree.

## 2b · Why the change is positive

Call the first receipt at 29 from 16 **P** and the first at 12 from 5 **Q**. Use route 27 for both experiments. Compare only intervals within each release.

1. **Q before P.** In the original late 7/5 release, the controller waits for Q before funding 16. Let B be the interval from Q to P.
2. **P before Q.** In the new 9/7 release, 3 first hears 0, enabling the funding at 16. Station 3 pays 10. Only after P does the controller buy one more payment at 3. That issue goes to 0, which pays 5, which pays 12. Let F be the interval from P to Q.

Both F and B are strictly positive. To compare their sizes, follow separate signed paths between their endpoints leaving 3 out. **All but six terms in F + B cancel.** The remainder is the delay from the receipt at 79 from 52 along the return through 110, 83, 110 and 79 to 52, less the direct return. The very same six terms give D(9) − D(7) on the early short route. The separate calibration proves that this difference is 2g. Hence

\[
2g=F+B>0.
\]

This comparison needs neither synchronized origins nor an estimate of the time the controller takes. The controller's order is essential to this proof. The paid reply establishes the direction, while the path used for timing avoids the controlled station.

## 1 and 2a · Failures and controls

The [first experiment](PEER_SIGN_PLAN.md) failed on both pairs. At 12 a payment from 25 preceded the third from 27. The two paths used to time P against Q separated. We changed just the first exit at 65 from 92 to 40. Then 65 paid 40 and 92 before paying 42, and 12 heard 27 first. Observer 5 now had the same first eight entries as on late 7/5, including the previously different interleaving of a receipt and an issue. In both versions and on both pairs, omitting the conditional purchase changed entry three at 3 from an issue to 0 to a receipt from 10.

**The reversed settings 7/9 failed the smaller calibration.** The timing path existed but the specified extra 10/8 release was insufficient. Adding early 10/7, 6/9 and 9/6 through 27 proves the same sum retrospectively. Neither sign experiment supplies calibration equations. The 9/7 proof stands without these extra releases.

## Replay

Run `python -IBS peer_steps.py` from this directory. The [original study](PEER_CLOCK.md#replay) supplies the older books. With the native dependencies run `python -IB peer_span.py step`, then repeat with `sign` and `hold`. Each command runs both service orders and checks the archived content. The new archives contain four shorter returns, four first attempts and controls, and four follow-ups and controls.
