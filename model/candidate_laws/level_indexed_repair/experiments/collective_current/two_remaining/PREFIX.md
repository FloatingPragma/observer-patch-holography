# Can a clock use its entire local record?

**Observer 123592 records the same first 183 payment bytes in two preparations.** Other observers can tell whether a reply went straight back. With one date per intake and dispatch, if directed transfers repeat their delays whenever both endpoint words repeat, the full panel assigns the same local interval 15 reference periods in one preparation and 14 in the other. No deterministic clock reading only this observer's record up to each mark can give both ratios.

[Changing the comparison](EXCHANGE.md) to include retained holdings or to use only earlier causal evidence permits a common clock on this prefix. Installing the two readers here also reveals an earlier difference. On a separate complete Level 0 sphere, even the installed reader's whole journal can hide a return. [Three marks](RATES.md) exclude a constant conversion between the two installed receipt clocks.

The reply comparison is a measurement on [level-indexed repair v0.1](../../../SPEC.md). The duration ratios require a calibration. The final law remains open. [Books and replay](prefix_run.py) · [Reader](prefix.py) · [Exact sums and dates](prefix_proof.json) · [Tests](../../../test_prefix_clock.py)

## 1 · What changed

Use the [ordinary preparation](REPLIES.md#reproduce-the-comparison) on seed 86068. Keep stock four everywhere it is used, all contacts, receiver priorities, empty label masks and the same total funding. Advance the starting door at 129291 by one and at 123614 by two, modulo three. These stations are five and four working contacts from 123592. Neither opening receives another grant.

We looked for a missed intake that another preparation could restore while keeping the paid sides and payers visible to the centre unchanged. For each trial we compared cumulative issues through the three incoming doors. A station with initial stock four has issued the smaller of three times its visits and three plus its cumulative receipts at the close of a visit. This follows by induction since at most three units arrive between visits. Counting how many of those issues pass through each door gives a way to screen starting directions. The choice of this pair was exploratory. All evidence below comes from fresh native settlements or the original books.

Both absorbing exteriors, of radii 118 and 120 around home 61797, settle. We reverse independent work on the larger one. Every retained book agrees through the laboratory cut at 106 half-services. The [locality calculation](joint_sphere.py) applies because all retained registers lie within nine contacts and \(106+9<118\). This gives a window on matching complete openings, including Level 202. It says nothing about a particular observed era of our universe. No date from the laboratory cut goes into a clock.

## 2a · What the centre misses

An intake is a group of consecutive receipts. Compare its end before the next dispatch. Observer 123592 starts with three issues. The next 40 intakes and their issues bring it to 90 receipts and 93 issues. All 183 bytes match, including the order of the sides and all payloads. The next byte differs. No source label, pair page or distinguished reader mark tells this observer the preparation. The comparison gives the observer no initial directions at other stations.

At credit 88 the centre pays 123599 for the 31st time. It next receives that neighbour's 35th payment in the intake ending at credit 90. The two books at the relay tell different stories.

| Opening | Relay credit at the intake of 31 | Immediate issues from 123599 | When 35 goes back to 123592 |
| --- | ---: | --- | --- |
| Ordinary | 101 | 123594, 123596 | Following intake |
| Two changed doors | 102 | 123594, 123596, 123592 | Same intake |

On the ordinary opening, 123599 sends its 35th payment to 123594, receives the 33rd payment from there, then pays 123592. This traces a dependency. It does not show that an individual unit followed the path.

**One bit from the relay suffices for this question.** Ask whether its intake closed at credit 102 or later. Here is why. The relay's issue order starts at side zero. The door to 123592 is third. The 35th payment on that door is issue 105. In every tested book the relay has already paid that door 34 times and has completed a short dispatch. The latter emptied its spendable balance. No later intake can rebuild a queue, since at most three units arrive and the next dispatch can spend all three. At the close of the next dispatch total issues must therefore equal total credits plus the original three extra units. It reaches 105 exactly when the closing credit is at least 102. The reader cuts the relay's book before those issues and checks its answer against the actual tickets.

This rule gives all 36 replies, including 23 immediate ones. It is a deduction checked on the same books. Without a report from elsewhere the identical pair excludes even a deterministic rule with unlimited memory of the local prefix for deciding this reply. The bit settles the binary question on this domain. The law has not been shown to deliver that bit automatically to the centre.

### Counting returns from nearby books

A [reader](relay_marks.py) can compare all 39 successive gaps in the common prefix. It uses books within two contacts of the centre. It has no threshold specific to ticket 35.

At station \(u\), take two successive intakes with one group of issues between them. Consider a neighbour \(v\) paid in that group and paying back in the second intake. Use the intake at \(v\) which immediately preceded its payment to \(u\).

1. If \(v\) heard from \(u\) in that intake, mark a direct return.
2. Otherwise, check whether \(v\) heard from \(u\) in its preceding intake. Also require a payment to \(v\) in its current intake from a neighbour \(w\) who had just heard from \(v\). If both hold, mark a return through \(w\).
3. Leave the gap unread if there is no witness. Require all positive witnesses to agree.

Here every working register starts occupied, there are no later admissions and no issue run in the selected books exceeds three payments. Thus an intake funds the very next dispatch. Each working door can pay once per dispatch. In the second case the payment from \(w\) certifies consecutive dispatches at \(v\). The intervening return runs \(v\) to \(w\) to \(v\). Since \(u\) has no intervening dispatch, the earlier payment that \(v\) received from \(u\) is the one under comparison. So the two marks trace two and four successive payments respectively. Alternating service explains agreement on the length of these chains. Calling one such pair of payments a period makes an activity counter.

In the ordinary opening, 38 direct returns are followed by one four-payment return. Either 123594 or 123596 suffices as the third reader for that last comparison. Removing both leaves it open. In the changed opening all 39 are direct. **One can read the extra return without any simulator dates.** In both cases the count between credits 3 and 6 is one period. The counts from 63 to 90 are 15 and 14. The timing argument below determines when other choices of durations must give these same ratios.

Across the twelve ordinary [windows](REPLIES.md), take every consecutive pair of intakes at working registers within four contacts of 123594. The reader finds 16,727 direct returns and 177 through another neighbour. It leaves 367 gaps unread. An independent search through the matched tickets up to length four gives the same counts, including the refusals. An unread gap can have a longer return. This is a joint calculation from records, with no additional bit in the native packets and no measured physical duration per transfer.

### Two ways a more distant reader can be wrong

The first 24 openings cross three choices at one side with four at the other and repeat with reversed receiver priorities. The original book and the changed pair helped select the test. The changes refer to the starting doors, with all other choices kept fixed.

* The first side stays unchanged, advances 129291 by one or advances 129380 by two.
* The second stays unchanged, advances 123614 by two or advances 129340 by one or two.

First ask 123594 whether it paid number 33 to the relay before receiving number 35 from it. Predict an immediate reply if so. This gives 12 of 24. Both advances at 129340 defeat it. The relay had already advanced farther through its doors.

We then used a different reading at 123594. Predict an immediate reply if number 35 from 123599 and number 23 from 123637 arrived in separate intakes. It gives 24 of 24 on the books used to choose it. We fixed this rule before the next 12 controls, at ordinary priority.

* Cross 129291 advanced by two or 129380 by one with no second change, 123614 advanced by one or 129340 advanced by one.
* Advance 123637 by one or two on each of three backgrounds. Use the ordinary preparation, then advance 129291 by one together with either 123614 by two or 129340 by one.

The second rule gives 10 of 12. It falsely predicts an immediate reply when 123637 advances by one on the changed pair with 123614, and by two on the ordinary background. The first rule gives 7 of 12. All tickets were present. These counts describe the designated preparations, with no sampling estimate.

## 2b · An obstruction for any clock using only the prefix

Use the two original preparations at ordinary priority. At 123592 let \(X\) be the interval from credit 3 to 6 and \(Y\) the interval from credit 63 to 90. All four marks close intakes. Use the full 28 books within four working contacts for the comparisons. Some comparisons come after credit 90. The timing test is retrospective.

Use [the same definition of disagreement](DRIFT.md) in each preparation. A type specifies a directed contact and both endpoint words. For repeated instances compare the sender's local span with the receiver's. Let \(D\) bound the absolute mismatch, in comparable units. No equality of rates or origins across preparations is assumed. The records alone do not measure \(D\) for physical time.

The [integer certificates](prefix_proof.json) give these inequalities. Subscripts 0 and 1 designate the ordinary and changed openings.

\[
 |15X_0-Y_0|\le75D_0,\qquad
 |14X_1-Y_1|\le94D_1 .
\]

To verify each sum, multiply the transfer delays by the listed signed weights. The weights cancel separately for every repeated type. Adding coefficients at each intake leaves \(10(15X_0-Y_0)\) or \(120(14X_1-Y_1)\). The positive weights total 750 and 11,280. One unit per transfer gives a consistent example in each case with zero disagreement. At zero disagreement **every** allowed assignment gives the indicated ratio.

### How much disagreement allows the same local clock?

A deterministic reading based only on the prefix gives the same 40 marks each time. Even allowing an independent positive affine calibration in each opening, these lists must coincide after setting the first mark to zero and the second to one. Write \(d_r=D_r/X_r\).

Use the second pair of signed sums, headed **common**. Again every type cancels within its own preparation. Each sum has nonzero coefficients only at the common marks. Adding them on the proposed common list leaves 38 times the first gap. The respective positive weights total 782 and 1,454. Thus

\[
 38\le782d_0+1454d_1,\qquad
 \max(d_0,d_1)\ge19/1118.
\]

The **dates** in the certificate attain this cutoff. They respect every local order and matched transfer, agree at all 40 central marks and give \(d_0=d_1=19/1118\). The reader checks all of these conditions with integers. The threshold is sharp for allowing one positive list of dates on this prefix, under the listed comparisons. It is an absolute disagreement in units of the first gap. It is not a percentage bound on rate error.

This obstruction applies to clocks computed from the observer's own ordered entries through each mark, including any deterministic memory of them with the same initial setting. A clock given an additional signal, a separate internal oscillator, an opening label or later records can behave differently. The comparison neither identifies proper time nor rules out the repair law. A physical calibration would have to establish how closely repetitions agree, including the effect of traffic on the relay.

## Replay

Run `python -IBS prefix.py` here with assertions enabled. To repeat the acquisitions use `python -IB prefix_run.py` and `python -IB prefix_run.py --controls` with NumPy and a C11 compiler. The uncompressed archive digests are

* `218bacab8e49dd186142f1c9ac318e4bb91111cff270a8d674344332209907b7` for [the initial comparisons](prefix.json.gz).
* `42a9666c1a0348be64d644aefecdf65d7ec9affa8edbfa03693f4c61226f7f60` for [the additional controls](prefix_controls.json.gz).
