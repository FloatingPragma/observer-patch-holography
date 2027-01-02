# Work, frequency and the payment between two clocks

**2a and 2b · OW-02/03/30.** Observer 11 gets a recurring signal. Observer 18 recognizes the same payments without seeing 11's postings. On the seven preparations below, **one grant saved means one pulse, two saved means twice the frequency**. The blank stays quiet in the measured interval. On other preparations the same savings can give different frequencies.

[Predict a pulse without a launch date](local/README.md) · [Where the changes do not add](second_line/README.md) · [Test the two pulses separately](gate/README.md) · [Forecast before new acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/26c25218c6db7c20f6537794e442f1e030f83879/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/rhythm/frequency/PLAN.md) · [Native records](records.json.gz) · [Acquire](acquire.py) · [Replay](read.py) · [Finite check](proof.py) · [Signal paths](../clocks/README.md)

## What 18 measures

Use the complete Level 0 [opening 1744](../../TWO.md), stock four, placement 1. The only two workers whose first extra grant immediately goes to collection are 34 and 37. Call these grants A and B. Prepare zero, one or two, clearing separately. Load 1 first, then load 0 on its second new receipt. Stop adding grants. Each payment from 11 to 18 brings the latest credit of 11. At the end of each intake containing such a payment, 18 saves that number and counts its **own outgoing payments**.

Here are five successive reports, subtracting the credit at launch and 15 per complete block. Read the columns in order. The headings count issues at 18, adding 12 per complete block.

| Preparation | 1 | 2 | 5 | 7 | 10 |
|---|---:|---:|---:|---:|---:|
| Blank | 4 | 6 | 10 | 12 | 15 |
| A | 4 | 6 | 10 | **13** | 15 |
| B | **5** | 6 | 10 | 12 | 15 |
| AB or BA | **5** | 6 | 10 | **13** | 15 |

A and B each advance **one** clock report by one. Each change recurs every twelve issues at 18. With both, the changes arrive at 1 and 7, exactly six issues apart. No condition on a phase at 11 enters this subtraction.

Even without aligning the launch, 18 can use the increases between consecutive reports. Mark a pulse on an increase of five or on four followed by three. On A the increases are 4, 2, 4, 3, 2. On B they are 5, 1, 4, 2, 3. The pair gives 5, 1, 4, 3, 2. This decision uses no period counter, price, knowledge of the preparation or choice of priority among arrivals.

## Does the sender see the same event?

At 11 write + for receipt and 0, 1, 2 for issues to 14, 18 and 0. Mark the final entry of `++12+++` or `+20+++1`. In the first case the next issue to 18 carries the mark. In the second that very issue does. The payload is the ordinary credit of 11. No detector output is appended.

| Prepared | Extra bids needed | Pulses at 11 per 30 postings | Pulses at 18 per 12 issues |
|---|---:|---|---|
| Blank | 2 | None | None |
| A | 1 | 23 | 7 |
| B | 1 | 8 | 1 |
| AB or BA | 0 | 8, 23 | 1, 7 |
| AA | 1 | 8 | 1 |
| BB | 1 | 24 | 6 |

**Example.** On AB, postings 308 and 323 at 11 predict pulses after issues 121 and 127 at 18. These are direct payments 51 and 54 on the link. They carry credits 155 and 163 above launch. They are eight sender receipts apart, then seven to the next one. The observed regular spacing depends on the clocks.

The work test is separate. After the release clears, how many extra unit bids must clear before a single probe at 26 gives both 13 and 16 at least three receipts? [The minimum](../README.md) is two on blank. Call the saving $q$. A second A or second B does not buy another saving. Matching both duplicates excludes counting the preparation grants.

## What was predicted

The detector choices came from a retrospective search including the pair. The [plan](PLAN.md) fixed them before **258 new native releases**. Reversing the traversal checks each signed record a second time. Both receipt priorities are counted, so the results are paired checks of a deterministic process.

* Test budgets at (1,0) of (240,240), (402,240) and (240,402). On all **42** runs of the seven starts, four successive periods from posting 301 and issue count 120 match the table. The two observers identify **exactly the same payments**. The five primary preparations also give the predicted individual credit reports. The price and full later probe are unchanged. Extra stock at a source that pays in full does not perturb the early payments. This tests the finite release and later clearance, with no change of opening.
* At 240 each, try every other first worker alone, followed by A, or followed by B. Use the same windows. Of 216 runs, 76 require more than two extra bids. The remaining **140** give the following transfer test. Require the predicted number of pulses and equal spacings throughout the window. For zero require silence. Joint success also requires identical payment numbers.

| Saving | Runs | Rate at 11 | Rate at 18 | Joint |
|---:|---:|---:|---:|---:|
| 0 | 50 | 28 | 18 | 18 |
| 1 | 70 | 36 | 56 | 34 |
| 2 | 20 | 2 | 0 | 0 |

**A discriminating control.** Prepare 20 then 37. The price still gives two savings. All eight marks at 11 agree with AB, right down to the payment numbers. At 18 the very same payments now arrive at 1 and **8**, giving successive gaps of seven and five. A change of unit cannot restore both gaps to six. The contrast between these two preparations survives both priorities.

**The reverse prediction.** On [all 1,482 one- and two-grant starts](domain/README.md) at 240 each, four consecutive pulses six issues apart at 18 suffice to identify the original pair and guarantee the later probe. Three can mislead. Only two of the 68 winning starts show this doubled rhythm. The [additional native control](controls.json.gz) checks the four pairs that double at 11 plus the three-pulse example, both orders and priorities. [Acquire](capture_controls.py) · [Verify](controls.py) · [LDC replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-rates)

## How much did calibration put in?

**At 18.** Calibrate using blank, A, B, AA and BB only. Consider rules on the last two report increases that stay silent on blank and fire once per turn on each of the other four. A single increase never suffices. Require the alert to identify the **first report that differs from the blank** on A, B and AA, using alignment only to set up the detector. Of 16 eligible rules, exactly one remains on these calibration words. Its accepted pairs are (2,5), (3,5) and (4,3). These reproduce the planned answers on the primary pair. The six-issue spacing follows from where the reports actually arrive. This deduction explains the fit retrospectively. The choice to measure the first deviation is explicit.

**At 11.** With the same calibration starts, allow any binary decision on the last $m$ postings. Require silence on blank and one pulse per turn on each other start. For $m$ from one through four no rule works. For five through nine entries the numbers of rules, identifying those agreeing on the observed training words, are 19, 100, 321, 808 and 1,735. **All** give two pulses per turn on AB. At each position the unordered pair of local windows from blank and AB equals that from A and B. Thus for *any* decision function $f$, even a nonlinear one,

$$f(AB)+f(\mathrm{blank})=f(A)+f(B)$$

pointwise. At ten postings the window can see both changes and this identity fails at one position. This is a statement about the measured signs and outgoing sides.

Uniform spacing at 11 requires more. Seven of the 321 eligible seven-entry rules put the A and B pulses opposite one another. Exactly one of these seven uses only two active words. This is the rule above. For example, accepting `12+++` or `120+1` also passes the one-pulse calibration, but gives gaps 11 and 19. The sender's phase choice matters.

## Why the recurring rates persist

[The proof checker](proof.py) extends the [finite calculation of arbitrary payment dates](../README.md#why-arbitrary-payment-dates-work-on-1744). Keep four more counters modulo their cycle totals. These count postings at 11, issues at 18, credits at 11 and payments from 11 to 18. At every direct receipt the sampled credit of 11 equals its value at the sending issue. No other path can already know a later value, since 11 cannot receive again during that payout.

All 4,363 reachable cases lead to seven cycles without further intervention. Each cycle advances those counters by 30, 12, 15 and 5 respectively. Counting the same directed issues in the two books identifies each report. The check uses the cyclic continuation for detector memory. In an actual finite release allow an extra cycle to fill that memory. A second BB timing can shift its marks to 8 and 1, with no change of rate. The other six preparations keep the displayed phases.

This argument covers up to two grants at 34 and 37, before launch or at arbitrary service boundaries while the two loaded sources maintain full payouts. The [finite stock bound](../README.md#why-arbitrary-payment-dates-work-on-1744) can provide any required number of cycles within journal capacity. The additional 162 grants at 0 or 1 restore the ready doors on clearance. [Order independence](../../../../../charge/coverage/all_sites/README.md) lets the price proof count those blocks first. Nothing requires pulses during startup or after depletion.

## What this means for OW-03 and OW-30

These observers can use a common dimensionless calibration on this family. Set one work unit and one pulse per thirty postings at 11 or twelve issues at 18 on A. Then $f_{11}=q/30$ and $f_{18}=q/12$ in cycles per corresponding local unit. The same grant price predicts the frequency ratio, and the observers can match the actual transmissions. This leaves a substantive alternative. Two phase-shifted single signals can interleave to produce the doubled rate on this contact. [The same trials at 32](second_line/README.md) exclude adding the individual changes everywhere. The gain in frequency of these readings alone does not identify a new rest-energy eigenmode.

Taking one grant as 511 keV and defining the clock unit by its Compton period would use the desired relation for calibration. Independent identification of a free matter frequency, a time and action calibration for $\hbar\omega=mc^2$, and a wavelength on that mode remain open. The [causal comparison](../clocks/README.md) also distinguishes the earliest possible paths from these delivered reports. There is no global elapsed time in this calculation.

Run `python3 -IBS read.py`, `python3 -IBS proof.py`, `python3 -IBS controls.py` and `python3 -IBS domain/read.py`. With the reference dependencies `python3 -IB acquire.py` and `python3 -IB capture_controls.py` regenerate the archives and compare every record.
