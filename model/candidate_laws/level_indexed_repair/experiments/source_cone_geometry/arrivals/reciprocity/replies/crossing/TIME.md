# Can separate groups tell when payments will meet?

**Three groups reconstruct the first 242 or 282 new intakes at 408 after seeing only two there.** This includes 114 irregular intakes across four ordinary Level 3 openings. Two local returns calibrate the comparison. Counting one tick per payment [fails on this neighbourhood](README.md). Keeping the order of exchanges lets the groups recover missing beats.

This is level-indexed repair v0.1. The final law remains open. [Plan and group membership](PANELS.md) · [Reader](panels.py) · [Score](meetings.py) · [Acquisition](probe.py)

## 2a · Seal 408's book after two intakes

Take placement one, seeds 48131 and 48611, both priorities and five original marks. In the first ordinary opening 408 gets one payment each from 387, 397 and 415 twice. The three groups predict this order for intake 128. For 129 they predict just 397 and 415. For 130 they predict all three again. All three predictions hold. On seed 48611 the first short group is 122. Both priorities confirm the missing payer in both seeds.

Each group has one payer, its two other neighbours and two further witnesses. No member belongs to two groups. Each reads incoming slots, blocks of consecutive receipts, the number of issues between blocks and the first paid side. All subsequent paid sides follow by rotation. The reader checks them against the copies kept for scoring. A group can hear payments from 408. It never uses the later intake order at 408 or another group's books to date a launch.

Take up to 900 intakes at each member. For each of the three payers, date as many successive outbound tickets to 408 as the group can certify, starting at ticket one. Take the earliest of their three last certified dates. Through that date every arrival is accounted for. A later ticket from any payer must follow its own earlier ones. Sort the dates, merging equal ones and using the first two intakes for payer priority. Compare that whole sequence with the sealed book. A date without any payment predicts no intake.

| Preparation | Books at 408 | Available intakes after two | Reconstructed in sequence | Of these missing a payer | Receipts in the sequence |
|---|---:|---:|---:|---:|---:|
| Ordinary stock four | 4 | 3,776 | 1,048 | 114 | 3,020 |
| [Seven reserve settings](RATES.md) | 28 | 30,522 | 16,380 | 636 | 48,470 |
| Stock two | 4 | 1,784 | 0 | — | — |

Every reconstructed sequence agrees, including the order inside each intake. Continuing with three payments at every intake fails on all 750 irregular groups. Timing evidence ends at the stated coverage. Some later tickets still have dates even though intervening ones do not. The seeds and settings reuse contacts. Reversed priority changes receipt order. It supplies no new draw of starting directions.

Stock two loses the early exchange pattern in all three groups on all four openings. For seed 48611 the first two intakes at 408 still look normal. Those two intakes alone would miss this failure.

## 2b · Extract the unit from returns

The [earlier contact comparison](../../../../../collective_current/flight_clocks/contact_clocks/README.md) dates a later paired broadcast given a reference listener's receipt. Here we reconstruct a sequence without disclosing any later pair. The [traffic comparison](../../../../../collective_current/flight_clocks/contact_clocks/widths/README.md) studies a different way of allowing delays to change.

An intake is the whole block of consecutive receipts before the next issue. Every nonempty intake forces an issue. The first three issues after the intake, or all if fewer, form its immediate dispatch. Count any further issues for ticket numbering only. A directed ticket matches by contact and ordinal in the two books. Call the date assigned to intake i at u \(t_u(i)\). Require strict increase locally. The hypothesis to test assigns a fixed positive delay \(d_{uv}\) to the transfer from a dispatching intake to the receiving intake, including handling. Each direction has its own delay. The origin at each station is immaterial to differences.

Across each internal edge, in one direction the first two immediate transfers match intake pairs \((1,1),(2,2)\). Backwards they match \((1,2),(2,3)\). Thus subtracting the first two equations in the first direction gives the same positive period \(P=t_u(2)-t_u(1)\) at both ends. The round trip reads P. The same subtraction on the two opening payments to 408 makes all three groups' periods agree at the receiver. There is no need to specify which way takes longer.

Write \(X_u(i)=(t_u(i)-t_u(1))/P\). For any later immediate ticket from i to j on the same contact, subtract the equation for the first immediate ticket from 1 to b. This gives
\[
 X_v(j)=X_u(i)+(b-1),\qquad b\in\{1,2\}.
\]
Start at each payer's first intake. Follow only forward tickets internal to its own group. All paths to a dated intake must agree. An immediate issue to 408 carries the same relative date as the sending intake, by the two opening matches. This predicts a shared intake for equal dates and distinct ordered intakes for unequal ones. These are reconstructions from the recorded preparations. They do not predict the entire future from the two intakes alone.

There is also a direct proof of the order comparison from the rule. During one dispatch the receiver gets all the paid contacts together. A chain of immediate dispatches advances one contact at a time. Two successive contacts return to the same lane. The opening returns fix which receipts line up. Equal lengths of such chains from the matched launches give the same receiving opportunity. This argument uses the order in the [law](../../../../../../service.c). No service number enters a reading of elapsed time.

## 2b · When is a date forced?

As a separate test allow traversal of a matched ticket backwards, subtracting its increment. This permits later evidence. On the finite system of immediate transfers within one group, after calibrating the first two intakes, the date is forced **exactly on the connected component of the first intake**. All the calibrated vertices lie in that component. A path fixes the value by the displayed equation. Conversely, translate every date in a different component by one sufficiently small common amount. All edge equations still hold, and strict local order survives because there are only finitely many inequalities. This converse assumes a solution. Here existence follows from assigning equal positive durations to successive service opportunities purely as a witness to feasibility. No assertion gives those opportunities a physical duration. The converse concerns the group's equations before looking at later events at 408.

| Comparison | Ordinary intakes recovered | Reserve intakes recovered |
|---|---:|---:|
| Two nearer witnesses per payer, forward only | 862 | 14,966 |
| Four witnesses per payer, forward only | 1,048 | 16,380 |
| Four witnesses, either direction | 1,200 | 16,792 |

With four witnesses the forward construction dates 3,704 of 6,888 immediate tickets after calibration on the ordinary openings and 58,348 of 65,640 on the reserve openings. This includes isolated dates after gaps. The two-way calculation dates 3,710 and 58,368 respectively. The scorer compares order and coincidences of all dated tickets. The longer continuous sequences come from bridging a few early gaps.

## 2b · What would make these clocks physical?

Suppose each directed delay differs from its first measured transfer delay by at most \(\epsilon\) in duration units. Let P now be the first period at 408. Subtracting the first two transfers bounds the period difference on an edge by \(\epsilon\). Every member is within three such comparisons of 408, so each local first period differs from P by at most \(3\epsilon\). The step equation in duration units therefore incurs at most \(4\epsilon\) per edge, one delay difference and at most one period error. For a path of L edges and the final dispatch to 408, the bound is \((4L+1)\epsilon\). Add the two path bounds when comparing two arrivals. A separation bigger than that sum preserves its sign. Exact equality needs more information at nonzero error.

The longest forward paths to dated launches have 774 links on the ordinary openings and 1,660 with the reserve, including isolated dates. Even a separation of one period is safe under the latter worst-case bound only if the delay tolerance is below P divided by 13,282. The path bound is sufficient and can be loose when errors cancel.

## 2b · Exactly how stable would the delays have to be?

There is a sharp answer when the two opening transfers used on every directed link have the same delay. Grant that calibration. All later immediate transfers on a link may differ from its opening delay by at most \(\epsilon\), where \(0\le\epsilon<P/2\). Take a payment at 408 with a forward certificate of relative date n, for \(n\ge2\). The interval T from the first intake at 408 to this one has the exact attainable range

\[
       nP-(2n-3)\epsilon \ \le T\le\
       nP+(2n-3)\epsilon .
\]

**Upper bound on the error.** From a payer's first intake the forward path to its later launch alternates increments 0 and 1. It has \(2n\) links before the final link to 408. Its first four matches are \((1,1),(1,2),(2,2),(2,3)\), all covered by calibration. Each subsequent link contributes at most one delay error in the subtracted equation. This includes the final link. There are \(2n+1-4\) such terms. The unit P agrees throughout by the opening comparisons.

**Attainment, even with all three witnesses.** For an existence proof assign duration \(P/2\) per successive receiving opportunity. Choose the origin at the first payer intake, so the first intake of 408 is at \(P/2\). This gives a feasible assignment on these preparations. Every member has the complete opening exchanges, and later immediate payments join consecutive opportunities even across gaps in a local book. The latest calibration arrival is at \(2P\). Replace each assigned date t by

\[
       f(t)=t+\lambda\max(0,t-2P),
       \qquad -2\epsilon/P\le\lambda\le2\epsilon/P .
\]

This function is strictly increasing, preserves all coincidences and fixes the calibration. Each later delay changes by at most \(\epsilon\). The stop date was \((n+1/2)P\). Varying \(\lambda\) realizes the entire interval above **on the same books**. Multiple agreeing routes cannot average away this common freedom. The assignment is a mathematical witness. Only the matched tickets enter the inference of n.

| Ordinary seed | Last intake in the continuous prediction | Ticket from 387 | From 397 | From 415 | n | Sharp error |
|---|---:|---:|---:|---:|---:|---:|
| 48131 | 244 | 232 | 236 | 241 | 243 | 483ε |
| 48611 | 284 | 265 | 271 | 277 | 283 | 563ε |

At each stop three differently numbered tickets give the same n. To keep the duration error strictly below half a period on both stops, an independent measurement must give \(\epsilon/P<1/1126\) in this model, or constrain the allowed changes in another way. The books alone give no physical value for this tolerance. Exact calibration here is an assumption on the initial delays. The earlier, looser bound allows error even at calibration.

Run `python -IBS meetings.py` here to check the pinned archive. Run `python -IB probe.py` with NumPy and a C compiler to settle all 36 openings again, reverse independent traversal, check native fingerprints and reproduce the saved data.
